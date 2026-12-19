# Unreleased

## Added

- Select DE432s by name for orbit replays and check JUICE Doppler and delay predictions against CSPICE and published station traces. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/47, https://github.com/dmitryduev/doppio/pull/49, https://github.com/dmitryduev/doppio/pull/50, https://github.com/dmitryduev/doppio/pull/52, https://github.com/dmitryduev/doppio/pull/53)

## Fixed

- Delay and Doppler tables now honor VEX clock changes within a scan and during a two-way signal's round trip. Counts that straddle a clock change report an error. (@dmitryduev in https://github.com/dmitryduev/doppio/pull/48)
