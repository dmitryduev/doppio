# CUDA for wideband FX

The optional `cuda` feature runs the FFT, station phase correction and baseline
accumulation on an NVIDIA GPU. The CPU still reads and aligns samples, applies
the Hann window, evaluates the delay model, selects spectral bins and normalizes
visibilities. The same build also supports [imaging](#imaging-and-positions).

## Build and select a device

```sh
cargo build --release --locked -p doppio-cli --features cuda
target/release/doppio correlate fx --help
```

Add `--cuda 0` to a `doppio correlate fx` command to use the first visible
device. Omit that option to use the CPU. Device selection follows the CUDA
driver's numbering, including `CUDA_VISIBLE_DEVICES` if set.

The feature uses [cudarc 0.19.10](https://crates.io/crates/cudarc/0.19.10)
with dynamic loading and CUDA 12.0 bindings. Building needs neither an NVIDIA
device nor a toolkit. For execution, use an NVIDIA host with a compatible
driver and CUDA toolkit, including [cuFFT](https://docs.nvidia.com/cuda/cufft/index.html)
and [NVRTC](https://docs.nvidia.com/cuda/nvrtc/index.html), on the trusted
library search path. NVRTC compiles the kernels at startup. Missing libraries
or an unavailable device produce an error. There is no automatic fallback.

## Compare on an NVIDIA host

The hardware test is opt-in. It fails if CUDA cannot be initialized.

```sh
cargo test --release --locked -p doppio-fringe --features cuda --test cuda \
    cuda_parity_and_throughput -- --ignored --nocapture
```

The impulse check covers the phase and delay signs, reversed baselines,
validity masks, additive outputs, DC, Nyquist and the short final batch.
The benchmark exercises the R2C path with stationary fringes and the C2C path
with rates up to 13 turns per window. Both runs process four stations × 64 windows × 32,768 real
samples, six baselines and all 16,385 bins. It uses deterministic, separately
windowed noise, a different phase and fractional sample delay on every
transform, and invalid windows. It reports the device name, median times over
nine iterations after warm-up, the single-thread CPU to CUDA time ratio, and
the largest of three errors per baseline and bin.

- The cross-power error is `abs(GPU_AB - CPU_AB) / sqrt(CPU_AA * CPU_BB)`.
- The two autocorrelation errors are relative to the CPU values.

All three must be finite and no larger than `1e-5`. Timing includes host-device
transfers, synchronization and addition to the host accumulator. It excludes
initialization, plan creation, disk I/O, windowing and final normalization.
Use the same complete observation on CPU and GPU to assess end-to-end speed.

## Implementation and checks

A reusable batched cuFFT plan takes contiguous, station-major, real f32
voltages. With a nonzero fringe rate, a kernel rotates every time sample about
the window center and cuFFT executes complex transforms. Zero-rate batches
take the real-to-complex path. A kernel rotates each station spectrum with positive
phase in turns, using the supplied f64 intercept and slope. The final kernel
assigns one thread per baseline and bin. It adds f32 cross-products and both
powers in f64 over exactly the jointly valid rows. Output is copied back
once per batch. A shorter batch reuses the plan and only consumes active rows.

Host checks run with `cargo test --locked -p doppio-fringe --features cuda --test cuda`.
The macOS checks cover the Rust build, setup rejection, missing-driver message
and analytic CPU reference. A separate host-side arithmetic check compiled
the kernel bodies with stand-ins for CUDA builtins and compared against NumPy
double precision on four FFT lengths from 16 to 262144. Maximum normalized
error was below 4.9 × 10⁻⁷ for stationary signals and 2.8 × 10⁻⁶ with fringe
rotation.

## Hardware measurements

On 16 December 2026, the opt-in hardware test passed three times on an NVIDIA RTX PRO 6000 Blackwell Server Edition with driver 615.71.09, CUDA 12.9.1 and an Intel Xeon Platinum 8562Y+. The release binary used Rust 1.92 for x86-64 Linux. NVRTC compiled the kernels at run time. The impulse, mask, short-batch and numerical comparisons all passed.

Each time is the median of three runs. Each run measured nine iterations after one warm-up. Speedup divides the single-thread CPU median by the GPU median. The last column gives the largest normalized error across all three runs.

| FX path | CPU | GPU | Speedup | Maximum error |
|---|---:|---:|---:|---:|
| Stationary fringes (R2C) | 39.129 ms | 2.431 ms | 16.10× | 6.772 × 10⁻⁷ |
| Moving fringes (C2C) | 62.811 ms | 2.572 ms | 24.42× | 6.768 × 10⁻⁷ |

These times cover one batch of four stations, 64 windows and 32,768 real samples per transform. They include transfers and synchronization. A complete scan also includes input, sample alignment, windowing, device setup and output.

### A complete scan

For the two-second [JIVE N24L2 workshop](https://archive.jive.nl/sfxc-workshop/n24l2/) integration on Cm–De, the inner RR command fell from 2.160 s to 1.080 s on one GPU. The fastest and slowest of the 20 final timings were 1.023 s and 1.108 s. The last column divides the two seconds of recorded data by wall time. Each command processes one parallel hand and one 32 MHz band.

| 2 s product | Original | + VDIF | + FX buffers | + Startup | + Pipeline | Real time |
|---|---:|---:|---:|---:|---:|---:|
| Inner RR | 2.160 s | 1.605 s | 1.254 s | 1.170 s | 1.080 s | 1.85× |
| Outer RR | 2.177 s | 1.620 s | 1.241 s | 1.234 s | 1.078 s | 1.86× |
| Inner LL | 2.154 s | 1.612 s | 1.257 s | 1.232 s | 1.069 s | 1.87× |
| Outer LL | 2.158 s | 1.613 s | 1.245 s | 1.178 s | 1.091 s | 1.83× |

Each time is the median of five fresh CLI processes on the same RTX PRO 6000 Blackwell Server Edition and Xeon Platinum 8562Y+ host. Each revision ran once in each position after one warm-up per revision and product. The run used two allocated vCPUs, CUDA 12.9.1 and driver 615.71.09. The [individual timings](benchmarks/n24l2.csv) are in microseconds. The baseline executable came from `54f2da8`, which differs from the parent `d1d3ccf` only in two Markdown files. Successive columns add `f948561`, `2486813`, `fa18770` and `b8f21ff` in order. On the same host, the CPU command took 7.746 s before and 6.862 s after for inner RR, medians of three runs after warm-up.

#### Where the time went

Separate instrumented release builds measured the following host wall times for inner RR, medians of three runs after warm-up. The timing probes surrounded each stage, including the wait for the GPU at the end of each batch. These two revisions still ran the stages in sequence.

| Stage | Original | After VDIF and FX buffer changes |
|---|---:|---:|
| Observation setup and indexing | 148.6 ms | 163.8 ms |
| CUDA initialization and kernel compilation | 226.9 ms | 226.6 ms |
| Batch allocation | 116.4 ms | 0.5 ms |
| Delay model and sample offsets | 11.8 ms | 11.6 ms |
| Read and unpack station samples | 731.4 ms | 187.3 ms |
| Check masks and apply Hann windows | 434.1 ms | 192.7 ms |
| CUDA batches including planning, transfers and readback | 372.2 ms | 370.4 ms |
| Lag, report assembly and JSON write | 2.0 ms | 2.4 ms |

The CLI prepares the observation while CUDA starts. During multi-batch integrations a scoped reader prepares at most one batch ahead of the backend. The two voltage buffers use 8 MiB together for this scan. The backend still sums the 124,999 overlapping windows in order. The process timings above include startup and shutdown. The stage medians omit teardown and do not sum to the wall times.

#### Reproduce the measurement

Build each revision in release mode with the same Rust compiler (1.92 here), lockfile and `cuda` feature. Follow the [calibrator example](CORRELATOR.md#1-correlate-a-calibrator) to fetch and check the excerpts and generate the two plain delay tables once. Use a fresh output filename for every run. For inner RR, time this whole command from process launch through exit.

```sh
target/release/doppio correlate fx ../raw/n24l2.vix --scan No0004 --start 2024-05-23T12:41:47 \
  --input Cm=../raw/n24l2_cm_no0004.vdif --input De=../raw/n24l2_de_no0004.vdif \
  --channel CH01 --band inner --channels 1024 --seconds 2 --zero-clock --del-dir ../del \
  --cuda 0 -q -o ../results/rr-inner-trial1.json
```

Use `CH02` for LL and `--band outer` for the other sideband. Omit `--cuda 0` for the CPU reference. Keep the recordings, delay tables and device fixed. Timing includes indexing, delay-table loading, CUDA setup, all FX batches, lag estimation and JSON output. Download and delay-table generation are separate. This benchmark uses a warm filesystem cache.

#### Correlation checks

All five CUDA builds produced byte-identical JSON per product, including lags, weights, SNRs and all 4,100 complex bins across the four products. The CPU matched the integer lags and sample weights. Its maximum absolute complex difference from CUDA was 1.111e-08 and the maximum SNR difference was 2.431e-06. Splitting inner RR into two one-second integrations yielded identical fitted delays and phases before and after. In the first second, shifting De by one second dropped the SNR from 27.43 to 5.56.

The [workshop comparison](CORRELATOR.md#1-correlate-a-calibrator) still fails the 10% SNR check for inner LL (+19.6%) and outer LL (+51.2%). Both inner lags are one sample below JIVE's values. [Replaying both delay models in SFXC](N24L2-REFERENCE.md) reproduces the bin shifts. The opt-in correction for a close SFXC comparison runs on the CPU.

![Measured lag peaks for all four N24L2 products](benchmarks/n24l2-lags.png)

![N24L2 visibility amplitudes and sky phases in 1 MHz averages](benchmarks/n24l2-spectra.png)

### Live display

In a separate session on one RTX PRO 6000 Blackwell Server Edition (driver 615.71.09, two allocated vCPUs), we compared the earlier pipelined executable (`b8f21ff`) with the new CLI running [Affogato](AFFOGATO.md) and writing an event log. Both ran in a 100×28 pseudo-terminal on the same device. Each cell is the median of three fresh processes per product after one warm-up, alternating execution order. [Download the paired timings](benchmarks/n24l2-live.csv).

| Cm–De, 2 s | Pipelined | Live + events | Live speed | SNR | Lag |
|---|---:|---:|---:|---:|---:|
| RR inner | 1.019 s | 1.140 s | 1.75× | 37.33 | +2 |
| RR outer | 1.019 s | 1.141 s | 1.75× | 51.74 | +2 |
| LL inner | 1.017 s | 1.138 s | 1.76× | 35.75 | +1 |
| LL outer | 1.021 s | 1.144 s | 1.75× | 45.96 | +1 |

Run the [same command](#reproduce-the-measurement) without `-q` and add `--live --events NEW_FILE.jsonl` for the second executable. The 11.8–12.1% wall time increase covers the change of executable and both options together. The timer starts after terminal setup and stops on process exit including JSON output. The terminal shows progress up to the last integration. Every pair produced byte-identical FX reports. Each event stream ended with the same complete baseline as the report.

## Imaging and positions

The same CLI build also accepts `--backend cuda` for `image` and `position`.
It uses the first visible device, selected with `CUDA_VISIBLE_DEVICES`.
Omit `--backend` for the CPU reference. A GPU requires compute capability
6.0 or newer, plus the driver and toolkit libraries above. There is no silent
fallback. For Python build the extension with `--features cuda` and pass
`backend="cuda"` to `doppio.image` or `doppio.position`.

```sh
doppio image cal.uvf --backend cuda --precision f64 --deconvolve rml -o sky.fits
doppio position cal.uvf --backend cuda --json
cargo test --release --locked -p doppio-image --features cuda --test cuda \
  -- --ignored --nocapture --test-threads=1
```

The [NUFFT](../crates/doppio-image/src/nufft.rs) uses the same oversampling,
kernel, centering and correction factors on both processors. CUDA spreads
points onto the fine grid with atomic additions, performs a 2-D cuFFT and
extracts the corrected image. RML and phase self-calibration use the
corresponding forward transform to predict visibilities. The plan, gridding
coordinates and fine grids are reused during the RML iterations. Imaging
weights, optimizer updates, CLEAN subtraction, restoration and the
double-precision astrometric fit run on the CPU. The direct transform
requires CPU. Summation order on a GPU can vary, particularly in single
precision.

The two optional hardware tests compare CPU and GPU dirty beams, images,
CLEAN and RML reconstructions at both precisions, then time a 380,000-sample
RML reconstruction end to end. The benchmark includes plan construction
and transfers. It makes no throughput assumption.

### Imaging replay

On an NVIDIA RTX PRO 6000 Blackwell Server Edition with driver 615.71.09,
a fresh process reconstructed 380,000 synthetic visibilities on a 512 by 512
grid, in single precision, with a 15-iteration limit and convergence after 9 RML iterations. The CPU path used two
Rayon threads on a Xeon Platinum 8562Y+ in the same sandbox. The times
include reconstruction and restoration. The input was already in memory.

| Trial | CPU NUFFT (s) | CUDA (s) | Largest restored pixel difference (Jy/beam) |
| --- | ---: | ---: | ---: |
| 1 | 0.971 | 0.837 | 1.199e-7 |
| 2 | 0.967 | 0.580 | 7.902e-8 |
| 3 | 0.966 | 0.578 | 1.199e-7 |

The median ratio was 1.67 on this allocation. CPU thread count, CUDA startup
and the workload matter. Run `cargo test --release --locked -p doppio-image
--features cuda --test cuda -- --ignored --nocapture --test-threads=1` on
the host of interest for the parity and benchmark tests.
