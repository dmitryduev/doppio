# Spacecraft observations in the EVN archive

The most useful public check is **[RM012C, scheduled on Mars Express](https://doi.org/10.48717/qvfc-sz03)**. One integration contains a strong spectral line on all four stations and six baselines. [JIVE distributes correlated visibilities](https://jive.eu/archive-introduction.html). These can check frequency, baseline orientation and closure. Testing the correlator from recorded voltages requires a separate baseband sample.

## Reproduce the measurement

Run from the repository root. The sample command makes two HTTPS range requests totaling 8,978,872 bytes and checks both SHA-256 digests before decoding anything. The cache and spectra directories below are outside the repository. The scripts declare their Python dependencies for uv.

```sh
uv run --script tools/evn_archive.py sample --cache ../evn-cache
uv run --script tools/evn_archive.py sample --cache ../evn-cache --offline \
    --spectra ../mex-spectra
EVN_CACHE=../evn-cache uv run --script docs/evn/test_archive.py
```

The last command also decodes the baseline, timestamps, source ID and complex peak directly from big-endian bytes, independent of the Astropy table reader. With both cache variables unset, it runs only synthetic and failure-path tests. After dependencies are installed, add `--offline` to `uv run` to prohibit package downloads.

[RM012C pass 3](https://archive.jive.nl/scripts/showfits.php?exp=RM012C_170808) file `rm012c_3_1.IDI44` contains the sample. Byte offsets 0–131071 contain the headers and auxiliary tables. Bytes 822891480–831739279 contain ten full UV_DATA rows, indexed 930–939 from zero. The tool reconstructs only those rows in memory. The [VO DataLink entry](https://evn-vo.jive.eu/evn/q/dl/dlmeta?ID=ivo%3A//jive.eu/~%3FRM012C_170808_3_1_MEX_8408.70MHz) independently associates this pass with MEX. The FITS header's `OBJECT` is a calibrator. Use each row's `SOURCE_ID` and the source table instead.

**The source label does not identify the transmitter.** The line lies 9.80 MHz below the 8420.432 MHz Mars Express carrier used elsewhere in this repository. A Doppler shift of that size would need 349 km/s along the line of sight. The filed X-band downlink of the ExoMars Trace Gas Orbiter, also in Mars orbit, is [8410.654321 MHz](https://www.acma.gov.au/node/3804), 20 kHz above the line and within ordinary Doppler. That frequency makes the Trace Gas Orbiter a candidate. Identifying the emitter would require an independent orbit and transmitter history for this pass. This replay checks archive decoding, frequency labeling and closure. It does not establish which spacecraft transmitted.

| Quantity | [Measured value](rm012c.json) |
| --- | --- |
| Source and integration | MEX, 2017-08-08 09:18:50.496768 UTC, 0.999936 s, RR |
| Common spectral maximum | Band 5, channel 1596, both one-based, 30.517578125 Hz per channel |
| FITS channel center | 8,410,634,613.037 Hz |
| Auto products | HH, NT, UR, T6 |
| Cross products | HH–NT, HH–UR, HH–T6, NT–UR, NT–T6, UR–T6 |
| Cross peak divided by median amplitude in its band | 1,672 to 16,370 |
| Closure in station order HH–NT–UR, HH–NT–T6, HH–UR–T6, NT–UR–T6 | −0.118012°, −0.045892°, +0.054985°, −0.017135° |

Each row is searched independently across all nine bands and 8,192 channels. For these upper sidebands, the frequency is the reference frequency plus band and source offsets plus the one-based channel displacement from `REF_PIXL` times the channel width. This number identifies a bin on the archived grid. It does not measure an absolute transmitter frequency to millihertz accuracy. The reported amplitudes are uncalibrated. Peak divided by median measures spectral contrast. A signal-to-noise estimate would require a noise model.

For stations in table order, the closure is the argument of `Vab Vbc conj(Vac)`. The four triangles share baselines. Small closures support a common compact signal and consistent relative phases. Conjugating every baseline together would still give small closures. Compare individual phases and the exact time and frequency as well. The optional export contains six directories of `time.npy`, `data.npy` and `weight.npy`, one time sample each from band 5. One integration cannot determine fringe rate. A narrow carrier alone cannot establish broadband group delay. These are SFXC outputs, so this check does not establish an independent baseband correlation or validate a spacecraft delay model.

## Five integrations through the fringe CLI

The optional series adds two integrations on each side of the reference sample. It fetches four extra ranges totaling 35,391,200 bytes when the central sample is cached. The complete run reads 44,370,072 bytes from one file. The cache is reusable. Choose a new directory for each spectra export.

```sh
uv run --script tools/evn_archive.py sample --series --cache ../evn-cache --spectra ../mex-five
doppio fringe ../mex-five/*.MEX.sub5 --vex docs/evn/rm012c-window.vex \
    --n-av 1 --bandwidth 250000 --peak poly9 --json
EVN_CACHE=../evn-cache EVN_SERIES_CACHE=../evn-cache DOPPIO_BIN=doppio \
    uv run --offline --script docs/evn/test_archive.py
```

The [series report](rm012c-series.json) covers FITS UV rows 910–959. Integration centers run from 09:18:48.496896 to 09:18:52.496640 UTC. All 50 spectral maxima occupied band 5, channel 1596. Both the net shift and the full excursion are zero **at channel resolution**. A smaller frequency drift can remain unresolved. The largest absolute closure across 20 triangles was 0.413575° on HH–NT–T6 at the final integration. These are direct measurements of the archived complex samples.

The [synthetic VEX window](rm012c-window.vex) groups the five times and four station codes for the CLI. JIVE's link to observing logs did not provide the original schedule for this observation. The synthetic file uses approximate station positions and the archived sub-band. Its five-second window and scan label exist only for this check. Do not use it to reconstruct delays, clocks or recording modes.

The CLI processed five spectra on each of six baselines with no skipped scans or
out-of-window samples. **All 30 group-delay fits were flagged** with the current
defaults. The broadband `detection` statistic ranged from 0.99 to 1.40 against
a threshold of 7. The separate `snr` field ranged from 3.12 to 13.53. Every
`phase_connected` was null. Running with `--detection 0 --rate-search never`
reproduces the older result of a single flagged fit. Use that setting only
to compare with the historical run.

The automated check verifies the exported complex phases at the peak. With
`DOPPIO_BIN` set it also checks all 30 timestamps, scan membership, finite
fit outputs, detection and phase flags.

A single strong carrier provides little independent frequency coverage.
Its lag response is broad enough for noise to move the maximum. In this
run fitted delays ranged from −699 to +1,838 microseconds. Compare carrier
phases directly at the spectral peak and use a broadband calibrator to
validate delay. See the [fringe guide](../CLI.md#fringe).

## Search and coverage

The [inventory](candidates.json) records 25 observations checked on 2026-12-15. Eleven had public FITS links covering 159 files. These counts include reference-source products, two tentative JUICE candidates and one dedicated calibrator survey. The catalog offers leads for verification and may miss other spacecraft recordings.

```sh
uv run --script tools/evn_archive.py search
uv run --script tools/evn_archive.py sources RM012C
uv run --script tools/evn_archive.py sources EM081A --product em081a_1_1.IDI3
```

The live search joins known codes and project prefixes with the [EVN index](https://archive.jive.nl/scripts/listarch.php?startYear=1996&endYear=2026), then scans distinct observation and target pairs in [evn.main](https://evn-vo.jive.eu/__system__/dc_tables/list/form). The initial run found 2,737 archive keys and 24,581 pairs spanning 2,024 observations. Only RM012C matched the spacecraft names and aliases in the query, with MEX and 38 time-tagged M220 targets. No direct BepiColombo match surfaced. The list can change as observations are released. The source command follows only explicitly public listings, requesting 128 KiB per pass by default or a single named product. It targets the binary-table layout used here.

Project descriptions, related observation codes, station feedback and schedules were checked separately. The [InSight project](https://evn-doi.jive.nl/project/ED045) and [RadioAstron project](https://evn-doi.jive.nl/project/EL053) yielded five entries missing from the main index. Station strings preserve the two-character codes listed by JIVE. A null string means the row was absent. Listed antennas can have missing data. A zero FITS count means no linked product was found. It says nothing about privately retained recordings. The evidence field distinguishes a measured visibility, a station report, a schedule, a project identification, a tentative candidate and a calibrator survey.

| Observations | Evidence and useful next check |
| --- | --- |
| [RM012C](https://evn-doi.jive.nl/project/RM012) | Start with the reproducible peak and closure above. Compare multiple epochs and neighboring calibrator scans before testing phase evolution. |
| [EC094C](https://archive.jive.nl/scripts/getfeed.php?exp=EC094C_240604) and [EC094D](https://archive.jive.nl/scripts/getfeed.php?exp=EC094D_250305) | Yebes reported JUICE despite a receiver gain issue in C. Irbene missed C. In D, Effelsberg reported a tentative detection and changed the IF setting, and Noto missed the observation. Prioritize C for a [three-station request](request.md). |
| [EC094A](https://archive.jive.nl/scripts/getfeed.php?exp=EC094A_231019) and [EC094B](https://archive.jive.nl/scripts/getfeed.php?exp=EC094B_240306) | Same series, mission unconfirmed in those reports. Effelsberg had only linear polarization in A. Yebes missed B. |
| [GR035](https://evn-doi.jive.nl/project/GR035) | The [VLBA schedule](https://www.vlba.nrao.edu/astro/VOBS/astronomy/dec13/gr035/gr035.vex) includes 119 MEX-labeled scans of 312. No0054 schedules Sc, Hn and Nl on MEXFLYBY for 540 s at 07:16 UTC on **29 December 2013**. The archive key begins the previous day. Check the date rollover and station-specific participation. |
| [EM081A and C](https://evn-doi.jive.nl/project/EM081) | Venus Express. All three A files list V1210–V1450 aliases. Sampled rows and the VO target index showed calibrators only. Confirm UV row source IDs before treating A as a spacecraft product. |
| [EC064](https://evn-doi.jive.nl/project/EC064) and [BC246A–C](https://evn-doi.jive.nl/project/BC246) | MRO, TGO and Mars Express tracking. [EC064 feedback](https://archive.jive.nl/scripts/getfeed.php?exp=EC064_180604) reports a spacecraft signal. Each public FITS source table lists just two sky sources. |
| [ED045A–G](https://evn-doi.jive.nl/project/ED045) | InSight. [ED045E](https://archive.jive.nl/scripts/getfeed.php?exp=ED045E_201021) reports an overflow when transmission began. B, D and F distribute sky sources. |
| [GG57A1](https://evn-doi.jive.nl/project/GG57A1), [GG57A2](https://evn-doi.jive.nl/project/GG57A2), [GG057B and C](https://evn-doi.jive.nl/project/GG057) | Cassini tests, a [Cassini/Mars Express rehearsal](https://www.vlba.nrao.edu/astro/VOBS/astronomy/nov04/gg057b/gg057b.sum) and [Huygens tracking](https://www.vlba.nrao.edu/astro/VOBS/astronomy/jan05/gg057c/gg057c.sum). C lists time-tagged TITAN aliases in files 1, 14 and 24. The VO index identifies only sky sources. |
| [EL053D](https://evn-doi.jive.nl/project/EL053) | Explicit satellite tracking. RadioAstron quasar imaging projects were excluded because the satellite served as a telescope. |
| [EP129](https://evn-doi.jive.nl/project/EP129) | JUICE phase-reference survey with 19 sources. Useful for testing reference-source processing. |

Use the observation DOI recorded in the inventory when citing EVN data. Keep all third-party data and cache directories outside the repository.
