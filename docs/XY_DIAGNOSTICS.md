# Diagnosing X-Y disagreements

Save the report from `doppio phaseref ... --json > report.json`. In
`feeds.measurements`, each measurement has its station, band, scan span
in seconds, source, feed angle (including a quarter turn when inferred),
elevation, and method. `products` means separate product fits, `joint`
combines weak products, and `tone` is a polarized line before subtracting
a constant. Compare with `feeds.track` to see what the subtraction did.
These are the measurements admitted to tracking. Failed fits have no row.

Run `python tools/xy_diagnostics.py report.json --window 300` to pair
each product fit and line measurement with the nearest joint fit in that
band at that station. Shorten the window to avoid crossing hardware changes.
Inspect both raw differences and differences at the same frequency. The
continuum phase at frequency f is the phase at band center minus 360 degrees
times delay in seconds times the signed frequency difference in Hz. A 10 ns
error across 10 MHz gives 36 degrees. Missing slopes stay null. Both continuum
methods already report at band center. A tone by itself gives no delay.
Pointing changes end a measurement even without a gap.

- A discrepancy scaling with signed frequency distance points to delay.
  Look for changes in the fitted slopes on bright sources.
- A half-turn near parallel feed angles warrants repeating the fit without
  the weak station. Compare the cross hands and inferred receptor orientation.
- Compare repeated pointings at different elevations and independent sources
  observed at similar elevation. Changing the receiver setup and source
  together confounds those effects. The same data alone cannot separate them.

## What the simulations tell us

Run the tool without a file to rotate an electric field (r, i) through
three synthetic feed angles. At -45, 0 and +45 degrees the offsets are
opposite with a zero between. For axial ratios 1.2, 1.5, 2, 2.5 and 3 the
largest absolute offsets are 10.39, 22.62, 36.87, 46.40 and 53.13 degrees.
The maximum over all orientations is atan((r² - 1)/(2r)). Ellipticity
can give the pattern, but those ratios alone cannot reach 57 degrees.
Reversing the circular convention reverses the signs.

Keep the 0.35 rad cut for astrometry. For one station with independent
zero-mean Gaussian error of width s, the coherent complex gain of the converted parallel hand
is (1 + exp(-s²/2))/2 on average. At 0.35, 0.6 and 1 rad this gives
0.970, 0.918 and 0.803. The station phase also changes by half the X-Y
error (10, 17 and 29 degrees rms). This simple calculation assumes no
wrong branch or step. A marginal station can add baseline coverage, but
a gain estimate alone cannot justify using it for a position. Use the
left-out counts and the check source to judge the surviving geometry.

Run `cargo test -p doppio-fringe --lib a_line_has_no_distinct -- --nocapture`.
A single channel contributes the same amplitude at every lag. With four
equal-amplitude products, each with a signal of 100 times the noise per
quadrature, the 512 channel estimates were 88.96 to 112.17 (median 100.15).
The legacy lag statistic was 1.76 to 9.93 (median 3.54) for 506 spectra.
Three pairs reached the edge of the lag window and were refused. This
explains a low lag statistic. It did **not** reproduce just one low product
beside three high ones. Check the other channels for continuum, leakage,
flags and multiple tones before attributing that pattern to an instrument.
Keep `fringe` SNR comparable with previous broadband fits. For a known
line use the coherent complex amplitude at the selected frequency divided
by the rms per quadrature in line-free channels, with the same integration
and rate correction. Searching many channels changes its false alarm rate.

