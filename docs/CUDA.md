# CUDA for wideband FX

The optional `cuda` feature runs the FFT, station phase correction and baseline
accumulation on an NVIDIA GPU. The CPU still reads and aligns samples, applies
the Hann window, evaluates the delay model, selects spectral bins and normalises
visibilities. The existing `gpu` feature for dirty images remains independent.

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
library search path. NVRTC compiles the kernels at start-up. Missing libraries
or an unavailable device produce an error. There is no automatic fallback.

## Compare on an NVIDIA host

The hardware test is opt-in. It fails if CUDA cannot be initialised.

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
transfers, synchronisation and addition to the host accumulator. It excludes
initialisation, plan creation, disk I/O, windowing and final normalisation.
Use the same complete observation on CPU and GPU to assess end-to-end speed.

## Implementation and checks

A reusable batched cuFFT plan takes contiguous, station-major, real f32
voltages. With a nonzero fringe rate, a kernel rotates every time sample about
the window centre and cuFFT executes complex transforms. Zero-rate batches
take the real-to-complex path. A kernel rotates each station spectrum with positive
phase in turns, using the supplied f64 intercept and slope. The final kernel
assigns one thread per baseline and bin. It adds f32 cross-products and both
powers in f64 over exactly the jointly valid rows. Output is copied back
once per batch. A shorter batch reuses the plan and only consumes active rows.

Host checks run with `cargo test --locked -p doppio-fringe --features cuda --test cuda`.
The macOS checks cover the Rust build, setup rejection, missing-driver message
and analytic CPU reference. A separate host-side arithmetic check compiled
the kernel bodies with stand-ins for CUDA builtins and compared against NumPy
double precision on four FFT lengths from 16 to 262144. Maximum normalised
error was below 4.9 × 10⁻⁷ for stationary signals and 2.8 × 10⁻⁶ with fringe
rotation. Hardware parity, NVRTC execution and speedup still require a run on
an NVIDIA node.
