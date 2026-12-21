# Correlate a lunar orbiter from two public recordings

On 10 June 2018 Dwingeloo and Shahe recorded the same 435.4 MHz telemetry from DSLWP-B (Longjiang-2), then in lunar orbit. The [observers’ account](https://destevez.net/2018/06/first-results-of-dslwp-b-amateur-vlbi/) describes the GPS timing, roughly 7,250 km baseline and 250 bit/s GMSK signal. The [CAMRAS archive](https://data.camras.nl/dslwp-b/) has raw IQ from **both** receivers.

In the 15 s starting at 04:49:56 UTC, near-field FX recovered a peak 19.1 times the stronger of two controls. The differential Doppler was +744.7854 Hz for Dwingeloo minus Shahe. A blind search on the original complex voltages gave +744.7839 Hz.

![DSLWP-B visibility spectrum, amplitudes and residual fringe rate for the near-field model and two controls](benchmarks/dslwp-b.png)

## Replay

From the repo root with Python 3.11+, NumPy, Astropy, curl and a current checkout, use a new output directory. Allow Doppio to populate its usual DE440s, Earth orientation, time, station and GPT3 data on the first run.

```sh
cargo build --locked -p doppio-cli
python tools/fetch_dslwp.py ../lunar
python tools/dslwp.py ../lunar ../lunar/run --doppio target/debug/doppio
```

The fetcher reads about 170 MB of compressed archive prefixes, checks their SHA-256 before unpacking the named packet, and checks the payloads and tracking excerpt again. Use `--offline` on the fetcher to verify a populated directory. The replay keeps both converted inputs, the schedule, configuration, orbit, three FX reports with full complex spectra and `summary.json`. Set `DOPPIO_OFFLINE=1` to use an existing Doppio data store.

## Signal path

1. Packet 1528606194 starts at 04:49:54.8441201875 UTC at Dwingeloo and 04:49:54.180006125 at Shahe. Each file contains 20 contiguous one-second blocks of little-endian complex float32 at 40 kSa/s. The 435 channel is centered at 435.4 MHz. The 436 MHz metadata field is the common frontend tuning.
2. Advance both streams to 04:49:55 with fractional-sample Fourier interpolation. Shift the complex spectrum to 0–40 kHz, take the real signal at 80 kSa/s and requantize with thresholds at 0 and ±0.98 standard deviations. Write 19 seconds of two-bit VDIF. The VEX and VDIF are transport files generated for this replay. The voltages are observations.
3. Convert the [9 June flight tracking prediction](https://github.com/bg2bhc/dslwp_dev/blob/423fdfd876746ca4d4d6bdb41b09398f8196ae05/program_tracking_dslwp-b_20180609.txt) from rotating Earth-fixed positions and velocities to geocentric inertial states with Astropy, including the velocity of the frame. Feed the UTC OEM to Doppio with [the observers’ site coordinates](https://github.com/daniestevez/jupyter_notebooks/blob/master/dslwp/dslwp_vlbi.script). The model uses GPT3, zero station clocks and no ionosphere or ocean loading. The fixed sky control uses the geocentric direction at 04:50:02.
4. Run `correlate fx` at 1,024 channels per 40 kHz in 15 one-second integrations. Sum the 13 complex bins within ±250 Hz of nominal RF in each integration. Search the same −0.5 to +0.5 Hz interval for each run. The peak is the maximum magnitude of the temporal Fourier sum divided by 15. Phase coherence divides the peak by the mean magnitude of the 15 complex sums. These are normalized FX amplitudes and coherence, with no flux calibration or SNR interpretation.

| Model or control | Peak | Phase coherence |
|---|---:|---:|
| Near-field orbit | 33.658 | 0.991 |
| Fixed direction | 1.763 | 0.613 |
| Near field, Shahe read 1 s late | 1.754 | 0.536 |

At the midpoint, the first-order prediction from the station delay rates is +744.8044 Hz. The best residual is −0.0190 Hz. Independently, align the original IQ by UTC alone, multiply Dwingeloo by the conjugate of Shahe and search the entire 40 kHz with a fourfold padded FFT and quadratic peak interpolation. The script checks that the estimates agree within one 15 s Fourier bin and that the near-field peak is at least five times each control.

The 1.5 mHz agreement measures consistency on one packet. Both paths see the same noise. A finer search grid does not establish that accuracy for the orbit. This modulated, narrow signal leaves absolute group delay sensitive to passband choice. Two receivers cannot test closure. A calibrated tracking experiment still needs a third station, a broadband calibrator and independent station clocks.
