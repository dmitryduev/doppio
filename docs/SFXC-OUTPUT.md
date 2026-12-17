# Compare an FX run with SFXC

Use the **same** recordings, VEX clock corrections, signal path, frequency range, channel count, UTC start and integration length. For a calibrator, run FX once with the station tables used by SFXC (`--del-dir`) and once with the native model. This separates the effect of the delay calculation from differences in channelization. Keep each FX JSON report, the SFXC .cor, and the control file together.

```sh
doppio correlate reference calibrator.cor fx.json \
    --source J0442-0017 --frequency 0 --out comparison.json
```

Omit `--out` to print JSON. The command requires a modern, named, little-endian SFXC v1 file. Select the exact source name and the **zero-based frequency index** from the SFXC setup station. Inspect the .cor with JIVE's `print_corfile.py` if unsure. The header does not give RF frequencies or a clock model. Verify bandwidth, LO, station clocks and processing settings against the control file and VEX separately.

The join uses experiment, source, UTC start and duration (1 ns tolerance), station codes, frequency index, sideband, circular polarization per station and channel count. Reversing a baseline swaps the hands and conjugates the spectrum. A scan gap or several frequency blocks for one slice need no special handling. Every FX baseline must have exactly one match with positive weight. Extra SFXC products are allowed. A missing product or a truncated record fails the command.

Use `--per-channel` to include `sfxc.spectrum` and `doppio.spectrum` in each comparison. Bin `k` is at `edge_hz ± k * bandwidth_hz / channels` with plus for U and minus for L. Both arrays use the FX baseline orientation and contain unadjusted `[real, imaginary]` pairs. Subtract them directly to inspect complex residuals, including the endpoints. The default summary omits both arrays.

The [N24L2 replay](N24L2-REFERENCE.md) builds SFXC, writes the control files and compares 8,200 complex bins across two sets of station delays.

## Read the comparison

The top-level `fx_sha256` is the SHA-256 of the original FX JSON file, including whitespace. It lets the [acceptance checks](CORRELATION-CHECKS.md) detect a stale comparison even when both runs use the same scan and stations.

Each element of `comparisons` describes one integration on one baseline. All complex input spectra have N+1 samples, including DC and Nyquist, in order away from the LO. The cross-product is first station times complex conjugate of second.

- `coherence` is the magnitude of the spectral inner product divided by both Euclidean norms. `phase_rad` is its argument, FX minus SFXC, in baseband convention. `amplitude_ratio` is the FX/SFXC ratio of RMS amplitudes. `rms` is the RMS complex difference before any gain, phase or delay adjustment. An undefined inner-product phase is an error.
- `sfxc` and `doppio` each give the `lag`, `amplitude` and `snr` of the absolute real inverse transform. This follows the JIVE diagnostic, including a circular 5% guard on either side of the peak. It measures the peak above the mean background in population standard deviations. It does not correct for search trials. SFXC's `weight` can be scaled for long integrations, so compare with FX `valid_samples` with care.
- Each `continuum` estimate uses the peak of a zero-padded complex transform sampled four times per lag, then a three-point parabola. `delay_lags` measures the phase slope in units of 1/(2 bandwidth) seconds. Its sign is opposite the real inverse-transform offset. `phase_rad` here is the phase at **band centre in sky convention**, with the lower sideband conjugated. The estimate is null for an unresolved flat peak. Use this diagnostic on a broadband detection. A single spectral line cannot constrain group delay, and noise can give an apparent maximum.

For an example setup see the [JIVE N24L2 tutorial](https://jive-vlbi.github.io/sfxc_workshop_2025/sfxc-basic-tutorial.html). The [public inputs](https://archive.jive.eu/sfxc-workshop/n24l2/) include recordings and schedules. Generate or obtain a separate SFXC correlation for a complex comparison. The tutorial's printed lag peaks alone cannot establish phase or fractional delay agreement.

## Reader API and limits

`doppio_io::sfxc::Reader::new(BufReader::new(file))` decodes one global header. Loop over `reader.next_block()?` until `None`. Use `header().station(code)` to resolve the station numbers, `block.ordered([a,b], frequency, sideband, [hand_a,hand_b])?` to select a product and `visibility.compare(&fx.spectrum)?` to compare it. The caller must check time, source and frequency grids. For the lag diagnostics use `doppio_fringe::sfxc_lag::{peak, continuum}`.

The reader accepts 64- and 84-byte legacy v1 headers with numeric IDs and named headers with station and source table offsets. Source IDs are unavailable for the legacy headers. A block contains one 16-byte slice header, 32-byte station UVW records, 24-byte sampler statistics and 8-byte baseline headers followed by pairs of little-endian f32s. The reader rejects non-finite values, malformed counts or offsets, global headers over 1 MiB and blocks over 256 stations, 512 streams, 262,144 products or 512 MiB of complex bins. It targets ordinary interferometry output. Pulsar metadata, phase calibration data and foreign byte orders are outside its scope.

The format follows the [JIVE output structures](https://code.jive.eu/JIVE/sfxc/src/commit/a6a1de15518b17e1dd3acff7120567082b191c4c/sfxc/include/output_header.h), [header writer](https://code.jive.eu/JIVE/sfxc/src/commit/a6a1de15518b17e1dd3acff7120567082b191c4c/sfxc/src/manager_node.cc), [visibility writer](https://code.jive.eu/JIVE/sfxc/src/commit/a6a1de15518b17e1dd3acff7120567082b191c4c/sfxc/src/correlation_core.cc) and [diagnostic tool](https://code.jive.eu/JIVE/sfxc/src/commit/a6a1de15518b17e1dd3acff7120567082b191c4c/sfxc/utils/print_corfile.py). Repository tests construct their own records.
