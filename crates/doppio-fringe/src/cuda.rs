//! Batched NVIDIA backend for [`crate::fx`]. Only the optional `cuda` feature
//! needs cudarc. The driver, cuFFT and NVRTC are loaded at run time.
//!
//! Build instructions and the CPU comparison are in `docs/CUDA.md`.

use crate::fx::{validate, validate_batch};
use cudarc::{
    cufft::{
        self, CudaFft, FftDirection,
        sys::{
            cufftType::{CUFFT_C2C, CUFFT_R2C},
            float2,
        },
    },
    driver::{self, CudaContext, CudaFunction, CudaSlice, CudaStream, LaunchConfig, PushKernelArg},
    nvrtc,
};
use doppio_core::{Error, Result};
use std::sync::Arc;

// x indexes frequency, y indexes a station-window row or a baseline. Rotate
// once per station rather than once per baseline. Each accumulator has one
// writer, so the summation order is stable without atomics.
const KERNELS: &str = r#"
extern "C" __global__ void fringe_stop(const float *input, const double *rates,
                                       float2 *complex_input, unsigned n) {
    const unsigned k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= n) return;
    const unsigned i = blockIdx.y * n + k;
    const double turns = rates[blockIdx.y] * (k - 0.5 * (n - 1));
    float s, c;
    sincosf((float)(6.2831853071795864769 * (turns - nearbyint(turns))), &s, &c);
    complex_input[i].x = input[i] * c;
    complex_input[i].y = input[i] * s;
}

extern "C" __global__ void rotate(float2 *spectra, const double2 *phase, unsigned bins, unsigned stride) {
    const unsigned k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= bins) return;
    const unsigned row = blockIdx.y;
    const unsigned i = row * stride + k;
    const double turns = phase[row].x + k * phase[row].y;
    float s, c;
    sincosf((float)(6.2831853071795864769 * turns), &s, &c);
    const float2 x = spectra[i];
    spectra[i].x = c * x.x - s * x.y;
    spectra[i].y = s * x.x + c * x.y;
}

extern "C" __global__ void correlate(const float2 *spectra, const bool *valid,
                                     const uint2 *pairs, double4 *output,
                                     unsigned bins, unsigned stride, unsigned blocks) {
    const unsigned k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= bins) return;
    const uint2 pair = pairs[blockIdx.y];
    double4 sum = {0., 0., 0., 0.};
    for (unsigned t = 0; t < blocks; ++t) {
        const unsigned a = pair.x * blocks + t, b = pair.y * blocks + t;
        if (!valid[a] || !valid[b]) continue;
        const float2 x = spectra[a * stride + k], y = spectra[b * stride + k];
        sum.x += x.x * y.x + x.y * y.y;
        sum.y += x.y * y.x - x.x * y.y;
        sum.z += x.x * x.x + x.y * x.y;
        sum.w += y.x * y.x + y.y * y.y;
    }
    output[blockIdx.y * bins + k] = sum;
}
"#;

fn failure<E: std::fmt::Debug>(action: &'static str) -> impl FnOnce(E) -> Error {
    move |e| Error::Other(format!("CUDA {action}: {e:?}"))
}

struct FringeStop {
    rates: CudaSlice<f64>,
    complex_input: CudaSlice<float2>,
}

/// A reusable plan and device buffers. A shorter final batch fills a prefix
/// of the rows. Unused transforms are independent and never enter the sums.
struct Batch {
    plan: CudaFft,
    stop: Option<FringeStop>,
    volts: CudaSlice<f32>,
    spectra: CudaSlice<float2>,
    phase: CudaSlice<[f64; 2]>,
    valid: CudaSlice<bool>,
    pairs: CudaSlice<[u32; 2]>,
    output: CudaSlice<[f64; 4]>,
    host: Vec<[f64; 4]>,
}

impl Batch {
    fn new(stream: &Arc<CudaStream>, fft: usize, rows: usize, pairs: usize, moving: bool) -> Result<Self> {
        let bins = fft / 2 + 1;
        let (kind, stride) = if moving { (CUFFT_C2C, fft) } else { (CUFFT_R2C, bins) };
        let (n, k) = (fft as i32, stride as i32);
        // Explicit distances for packed R2C or full-length complex spectra.
        let plan = CudaFft::plan_many(&[n], Some(&[n]), 1, n, Some(&[k]), 1, k, kind, rows as i32, stream.clone())
            .map_err(failure("cuFFT plan"))?;
        let stop = if moving {
            Some(FringeStop {
                rates: stream.alloc_zeros(rows).map_err(failure("rate allocation"))?,
                complex_input: stream.alloc_zeros(rows * fft).map_err(failure("complex input allocation"))?,
            })
        } else {
            None
        };
        Ok(Self {
            plan,
            stop,
            volts: stream.alloc_zeros(rows * fft).map_err(failure("voltage allocation"))?,
            spectra: stream.alloc_zeros(rows * stride).map_err(failure("spectrum allocation"))?,
            phase: stream.alloc_zeros(rows).map_err(failure("phase allocation"))?,
            valid: stream.alloc_zeros(rows).map_err(failure("mask allocation"))?,
            pairs: stream.alloc_zeros(pairs).map_err(failure("baseline allocation"))?,
            output: stream.alloc_zeros(pairs * bins).map_err(failure("output allocation"))?,
            host: vec![[0.; 4]; pairs * bins],
        })
    }
}

/// NVIDIA device, kernels and reusable working storage for a single FX setup.
pub struct Cuda {
    fft: usize,
    stations: usize,
    stream: Arc<CudaStream>,
    stop: CudaFunction,
    rotate: CudaFunction,
    correlate: CudaFunction,
    batch: Option<Batch>,
}

impl Cuda {
    pub(crate) fn dimensions(&self) -> (usize, usize) {
        (self.fft, self.stations)
    }
    /// Device is a zero-based visible CUDA ordinal. All dependencies are
    /// checked before creating a context so a missing toolkit is an error.
    pub fn new(fft: usize, stations: usize, device: usize) -> Result<Self> {
        validate(fft, stations)?;
        if device > i32::MAX as usize {
            return Err(Error::out_of_range("CUDA device", device.to_string()));
        }
        // SAFETY: probe only the standard driver/toolkit library names from
        // cudarc on the trusted system loader path, never a recording path.
        unsafe {
            if !driver::sys::is_culib_present() {
                return Err(Error::Missing("CUDA driver. Select CPU or use an NVIDIA host with CUDA installed".into()));
            }
            if !cufft::sys::is_culib_present() || !nvrtc::sys::is_culib_present() {
                return Err(Error::Missing("CUDA toolkit libraries. Install cuFFT and NVRTC or select CPU".into()));
            }
        }
        let ctx = CudaContext::new(device).map_err(|e| {
            Error::Other(format!("CUDA device {device} unavailable ({e:?}). Check visible GPUs or select CPU"))
        })?;
        let stream = ctx.new_stream().map_err(failure("stream creation"))?;
        let ptx = nvrtc::compile_ptx(KERNELS).map_err(failure("NVRTC compilation"))?;
        let module = ctx.load_module(ptx).map_err(failure("loading PTX"))?;
        let stop = module.load_function("fringe_stop").map_err(failure("loading fringe_stop"))?;
        let rotate = module.load_function("rotate").map_err(failure("loading rotate"))?;
        let correlate = module.load_function("correlate").map_err(failure("loading correlate"))?;
        Ok(Self { fft, stations, stream, stop, rotate, correlate, batch: None })
    }

    /// Device name reported by the driver.
    pub fn name(&self) -> Result<String> {
        self.stream.context().name().map_err(failure("device name"))
    }

    /// Accept windowed voltages in station, block, sample order. For each
    /// station-block row supply [reduced turns, turns/bin] and a validity bit.
    /// Add [Re(A B*), Im(A B*), |A|², |B|²] for jointly valid blocks to each
    /// baseline and bin in `output`, including DC and Nyquist.
    pub fn process(
        &mut self,
        samples: &[f32],
        phase: &[[f64; 2]],
        valid: &[bool],
        pairs: &[[usize; 2]],
        output: &mut [[f64; 4]],
    ) -> Result<()> {
        static ZERO_RATES: [f64; 64 * 128] = [0.; 64 * 128];
        let rates = ZERO_RATES.get(..phase.len()).ok_or_else(|| Error::out_of_range("CUDA", "too many windows"))?;
        self.process_with_rates(samples, phase, rates, valid, pairs, output)
    }

    /// Apply each row's fringe rate in cycles per input sample about the
    /// window center before transforming. Nonzero rates need complex FFTs.
    pub fn process_with_rates(
        &mut self,
        samples: &[f32],
        phase: &[[f64; 2]],
        rates: &[f64],
        valid: &[bool],
        pairs: &[[usize; 2]],
        output: &mut [[f64; 4]],
    ) -> Result<()> {
        if rates.len() != phase.len() || rates.iter().any(|v| !v.is_finite()) {
            return Err(Error::parse("CUDA", "invalid fringe rate vector"));
        }
        let moving = rates.iter().any(|&v| v != 0.);
        let blocks = validate_batch(self.fft, self.stations, samples, phase, valid, pairs, output)?;
        if pairs.is_empty() {
            return Ok(());
        }
        // cuFFT uses signed 32-bit sizes. CUDA grids have at most 65535 y
        // blocks. validate_batch bounds the number of rows by 64 * 128.
        if samples.len() > i32::MAX as usize || output.len() > 8_000_000 || pairs.len() > 65535 {
            return Err(Error::out_of_range("CUDA batch", "too many samples or baseline bins"));
        }
        let stream = &self.stream;
        if self
            .batch
            .as_ref()
            .is_none_or(|b| b.phase.len() < phase.len() || b.pairs.len() != pairs.len() || moving != b.stop.is_some())
        {
            self.batch = None;
            self.batch = Some(Batch::new(stream, self.fft, phase.len(), pairs.len(), moving)?);
        }
        let b = self.batch.as_mut().unwrap();
        let packed: Vec<_> = pairs.iter().map(|&[a, d]| [a as u32, d as u32]).collect();
        stream.memcpy_htod(samples, &mut b.volts).map_err(failure("voltage upload"))?;
        stream.memcpy_htod(phase, &mut b.phase).map_err(failure("phase upload"))?;
        stream.memcpy_htod(valid, &mut b.valid).map_err(failure("mask upload"))?;
        stream.memcpy_htod(&packed, &mut b.pairs).map_err(failure("baseline upload"))?;

        let n = self.fft as u32;
        let bins = n / 2 + 1;
        let stride = if moving { n } else { bins };
        let blocks = blocks as u32;
        let grid = |cols: u32, rows| LaunchConfig {
            grid_dim: (cols.div_ceil(256), rows, 1),
            block_dim: (256, 1, 1),
            shared_mem_bytes: 0,
        };
        if let Some(stop) = b.stop.as_mut() {
            stream.memcpy_htod(rates, &mut stop.rates).map_err(failure("rate upload"))?;
            // SAFETY: all buffers are distinct, with one rate and n real
            // and complex samples per active row. The last warp checks k.
            unsafe {
                stream
                    .launch_builder(&self.stop)
                    .arg(&b.volts)
                    .arg(&stop.rates)
                    .arg(&mut stop.complex_input)
                    .arg(&n)
                    .launch(grid(n, phase.len() as u32))
                    .map_err(failure("fringe rotation"))?;
            }
            b.plan
                .exec_c2c(&mut stop.complex_input, &mut b.spectra, FftDirection::Forward)
                .map_err(failure("cuFFT C2C"))?;
        } else {
            b.plan.exec_r2c(&b.volts, &mut b.spectra).map_err(failure("cuFFT R2C"))?;
        }
        // SAFETY: each pointer is a distinct device buffer on this stream.
        // CUDA vector types and their Rust arrays have identical element
        // widths and packed strides. The grid matches allocated rows, bins
        // are guarded in each kernel, and validate_batch checks every pair.
        // Both kernels and the readback are ordered on the plan's stream.
        unsafe {
            stream
                .launch_builder(&self.rotate)
                .arg(&mut b.spectra)
                .arg(&b.phase)
                .arg(&bins)
                .arg(&stride)
                .launch(grid(bins, phase.len() as u32))
                .map_err(failure("phase rotation"))?;
            stream
                .launch_builder(&self.correlate)
                .arg(&b.spectra)
                .arg(&b.valid)
                .arg(&b.pairs)
                .arg(&mut b.output)
                .arg(&bins)
                .arg(&stride)
                .arg(&blocks)
                .launch(grid(bins, pairs.len() as u32))
                .map_err(failure("baseline accumulation"))?;
        }
        stream.memcpy_dtoh(&b.output, &mut b.host).map_err(failure("output download"))?;
        stream.synchronize().map_err(failure("batch completion"))?;
        for (dst, src) in output.iter_mut().zip(&b.host) {
            for i in 0..4 {
                dst[i] += src[i];
            }
        }
        Ok(())
    }
}
