# Unreleased

## Added

- Correlate two-bit VDIF and Mark 5B scans on the CPU or an NVIDIA GPU, watch live fringes from the CLI or Python, search for clock delays, compare complex channels with SFXC and replay a lunar downlink with the near-field model. Track drifting carriers on the CPU and inspect spectra offline or in an MCP App. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/24, https://github.com/dmitryduev/doppio/pull/25, https://github.com/dmitryduev/doppio/pull/26, https://github.com/dmitryduev/doppio/pull/27, https://github.com/dmitryduev/doppio/pull/28, https://github.com/dmitryduev/doppio/pull/29, https://github.com/dmitryduev/doppio/pull/30, https://github.com/dmitryduev/doppio/pull/31, https://github.com/dmitryduev/doppio/pull/32, https://github.com/dmitryduev/doppio/pull/34, https://github.com/dmitryduev/doppio/pull/35, https://github.com/dmitryduev/doppio/pull/36, https://github.com/dmitryduev/doppio/pull/37, https://github.com/dmitryduev/doppio/pull/38, https://github.com/dmitryduev/doppio/pull/39, https://github.com/dmitryduev/doppio/pull/40, https://github.com/dmitryduev/doppio/pull/41, https://github.com/dmitryduev/doppio/pull/42, https://github.com/dmitryduev/doppio/pull/43, https://github.com/dmitryduev/doppio/pull/44, https://github.com/dmitryduev/doppio/pull/45, https://github.com/dmitryduev/doppio/pull/46)
- Select DE432s by name for orbit replays and check JUICE Doppler and delay predictions against CSPICE and published station traces. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/47, https://github.com/dmitryduev/doppio/pull/49, https://github.com/dmitryduev/doppio/pull/50, https://github.com/dmitryduev/doppio/pull/52, https://github.com/dmitryduev/doppio/pull/53)
- Find a worked example for each job in `docs/USE-CASES.md`, an agent guide to the whole toolbox in `docs/AGENT.md`, and draw terminal pictures from real runs with `tools/term_svg.py`. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/59)
- `doppio fringe` finds fringes that turn: where a scan has an interval that is not detected it searches for the fringe rate, removes it before averaging and reports it in a new `rate` column (`--rate-search auto|always|never`; `rate_search` in Python). (@dmitryduev in https://github.com/dmitryduev/doppio/pull/62)

## Changed

- The fringe fit reports an error for a scan with fewer than 20 spectral points, where the fitted SNR was meaningless before (about 1e16). For a lag peak near the edge of the lag window it now takes the noise from both sides, which changes the SNR of such peaks. Delays and phases are unchanged. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/26)

## Fixed

- Track the transmitting clock separately when a two-way spacecraft signal returns after a rate change. Reject a tone integration that crosses a clock jump during transmission. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/54)
- Check the number of carrier search trials against each integration duration so that understated trial counts cannot inflate the corrected SNR. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/55)
- Keep the last valid Affogato spectrum visible after a damaged event, flag the skipped record and resume reading the live stream. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/56)
- Verify that paired SFXC comparisons use the same schedules, station clocks, recording metadata and products even when both file hashes match. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/57)
- `doppio fringe` no longer reports noise as fringes. A new `detection` column measures each lag peak against its background, and fringes below `--detection` (7 by default) are flagged and left out of the phase connection. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/60)
- Delay and Doppler tables now honor VEX clock changes within a scan and during a two-way signal's round trip. Counts that straddle a clock change report an error. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/48)
- The hint after a file missing from the data store names the options `doppio data fetch` takes. It said 'the same options', and `data fetch` refuses a product command's own, such as `--near-field`. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/61)
