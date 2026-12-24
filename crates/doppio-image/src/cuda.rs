//! CUDA imaging transforms. The geometry, kernel and correction factors come
//! from the CPU NUFFT. A device plan keeps its two fine grids, point layout,
//! cuFFT plan and kernels across successive model evaluations. It also moves
//! the crop and centering onto the device, avoiding fine-grid host transfers.

use std::{cell::RefCell, sync::Arc};

use crate::{Complex, ImageOptions, Nufft, Precision, backend::MAX_WIDTH};
use cudarc::{
    cufft::{
        self, CudaFft, FftDirection,
        sys::{
            cufftType::{CUFFT_C2C, CUFFT_Z2Z},
            double2, float2,
        },
    },
    driver::{self, CudaContext, CudaFunction, CudaSlice, CudaStream, LaunchConfig, PushKernelArg},
    nvrtc,
};
use doppio_core::{Error, Result};

fn failure<E: std::fmt::Debug>(step: &'static str) -> impl FnOnce(E) -> Error {
    move |e| Error::Other(format!("CUDA imager {step}: {e:?}"))
}

enum Work {
    Single(CudaSlice<float2>, CudaSlice<float2>),
    Double(CudaSlice<double2>, CudaSlice<double2>),
}

pub(crate) struct Plan {
    stream: Arc<CudaStream>,
    fft: CudaFft,
    pixels: CudaFunction,
    points: CudaFunction,
    n: u32,
    nf: u32,
    count: u32,
    width: u32,
    beta: f64,
    ix: CudaSlice<u32>,
    iy: CudaSlice<u32>,
    order: CudaSlice<u32>,
    dx: CudaSlice<f64>,
    dy: CudaSlice<f64>,
    correction: CudaSlice<f64>,
    work: RefCell<Work>,
}

impl Plan {
    pub(crate) fn new(n: usize, x: &[f64], y: &[f64], opt: &ImageOptions) -> Result<Self> {
        if x.is_empty() || x.len() > i32::MAX as usize || n > 32768 {
            return Err(Error::out_of_range(
                "CUDA grid",
                "need 1..=2147483647 samples and at most 32768 pixels per side",
            ));
        }
        // SAFETY: probe the standard CUDA driver and toolkit names from the
        // system loader path. No library name is taken from input files.
        unsafe {
            if !driver::sys::is_culib_present() || !cufft::sys::is_culib_present() || !nvrtc::sys::is_culib_present() {
                return Err(Error::Missing(
                    "CUDA imaging needs an NVIDIA driver, cuFFT and NVRTC. Select the CPU backend or install CUDA"
                        .into(),
                ));
            }
        }
        let context = CudaContext::new(0).map_err(failure("device 0"))?;
        let stream = context.new_stream().map_err(failure("stream"))?;
        let (major, minor) = context.compute_capability().map_err(failure("compute capability"))?;
        let capability = major * 10 + minor;
        if capability < 60 {
            return Err(Error::Missing("CUDA imaging requires compute capability 6.0 or later".into()));
        }
        let (real, kind, default_tol) = match opt.precision {
            Precision::F64 => ("double", CUFFT_Z2Z, 1e-9),
            Precision::F32 => ("float", CUFFT_C2C, 1e-5),
        };
        let src = format!(
            "typedef {real} Real; typedef {real}2 Pair;\n#define MAX_WIDTH {MAX_WIDTH}\n{}",
            include_str!("image.cu")
        );
        // compute_75 supports native double atomics on Turing and newer GPUs
        // even with a toolkit predating the particular GPU.
        let options = nvrtc::CompileOptions {
            options: vec![format!("--gpu-architecture=compute_{}", capability.min(75))],
            ..Default::default()
        };
        let ptx = nvrtc::compile_ptx_with_opts(src, options).map_err(failure("compiling image kernels"))?;
        let module = context.load_module(ptx).map_err(failure("loading image kernels"))?;
        let geometry = Nufft::<f64>::new(n, x, y, opt.tolerance.unwrap_or(default_tol))?;
        let p = geometry.points();
        let nf = p.nf;
        let fft = CudaFft::plan_2d(nf as i32, nf as i32, kind, stream.clone()).map_err(failure("planning cuFFT"))?;
        let work = match opt.precision {
            Precision::F32 => Work::Single(
                stream.alloc_zeros(nf * nf).map_err(failure("allocating grid"))?,
                stream.alloc_zeros(nf * nf).map_err(failure("allocating FFT result"))?,
            ),
            Precision::F64 => Work::Double(
                stream.alloc_zeros(nf * nf).map_err(failure("allocating grid"))?,
                stream.alloc_zeros(nf * nf).map_err(failure("allocating FFT result"))?,
            ),
        };
        Ok(Self {
            fft,
            points: module.load_function("points").map_err(failure("loading points"))?,
            pixels: module.load_function("pixels").map_err(failure("loading pixels"))?,
            n: n as u32,
            nf: nf as u32,
            count: p.len() as u32,
            width: p.kernel.width as u32,
            beta: p.kernel.beta,
            ix: stream.clone_htod(&p.ix).map_err(failure("uploading x bins"))?,
            iy: stream.clone_htod(&p.iy).map_err(failure("uploading y bins"))?,
            order: stream.clone_htod(&p.order).map_err(failure("uploading order"))?,
            dx: stream.clone_htod(&p.dx).map_err(failure("uploading x offsets"))?,
            dy: stream.clone_htod(&p.dy).map_err(failure("uploading y offsets"))?,
            correction: stream.clone_htod(&geometry.correction).map_err(failure("uploading correction"))?,
            work: RefCell::new(work),
            stream,
        })
    }

    fn apply(&self, input: &[double2], forward: bool) -> Result<Vec<double2>> {
        let npix = (self.n * self.n) as usize;
        let (from, to) = if forward { (npix, self.count as usize) } else { (self.count as usize, npix) };
        if from != input.len() {
            return Err(Error::out_of_range("CUDA input", "size does not match the transform plan"));
        }
        let data = self.stream.clone_htod(input).map_err(failure("uploading input"))?;
        let mut out = self.stream.alloc_zeros::<double2>(to).map_err(failure("allocating output"))?;
        let dir = if forward { FftDirection::Forward } else { FftDirection::Inverse };
        let mut work = self.work.borrow_mut();
        match &mut *work {
            Work::Single(a, b) => {
                self.stream.memset_zeros(a).map_err(failure("clearing grid"))?;
                self.kernel(a, &data, &mut out, forward, true)?;
                self.fft.exec_c2c(a, b, dir).map_err(failure("single FFT"))?;
                self.kernel(b, &data, &mut out, forward, false)?;
            }
            Work::Double(a, b) => {
                self.stream.memset_zeros(a).map_err(failure("clearing grid"))?;
                self.kernel(a, &data, &mut out, forward, true)?;
                self.fft.exec_z2z(a, b, dir).map_err(failure("double FFT"))?;
                self.kernel(b, &data, &mut out, forward, false)?;
            }
        }
        self.stream.clone_dtoh(&out).map_err(failure("reading result"))
    }

    fn kernel<T>(
        &self,
        grid: &mut CudaSlice<T>,
        input: &CudaSlice<double2>,
        output: &mut CudaSlice<double2>,
        forward: bool,
        before_fft: bool,
    ) -> Result<()> {
        let flag = u32::from(forward);
        // SAFETY: Plan::new selects the same Pair type for both grids, cuFFT
        // and the module. The checked input and output lengths are n² pixels
        // and count samples in the selected direction. Geometry from Points
        // supplies one entry per sample, a permutation, and width <= MAX_WIDTH.
        // Both kernels guard their launches and wrap grid indices modulo nf.
        unsafe {
            if forward == before_fft {
                self.stream
                    .launch_builder(&self.pixels)
                    .arg(grid)
                    .arg(input)
                    .arg(output)
                    .arg(&self.correction)
                    .arg(&self.n)
                    .arg(&self.nf)
                    .arg(&flag)
                    .launch(LaunchConfig::for_num_elems(self.n * self.n))
            } else {
                self.stream
                    .launch_builder(&self.points)
                    .arg(grid)
                    .arg(input)
                    .arg(output)
                    .arg(&self.ix)
                    .arg(&self.iy)
                    .arg(&self.order)
                    .arg(&self.dx)
                    .arg(&self.dy)
                    .arg(&self.count)
                    .arg(&self.nf)
                    .arg(&self.width)
                    .arg(&self.beta)
                    .arg(&flag)
                    .launch(LaunchConfig::for_num_elems(self.count))
            }
        }
        .map_err(failure("launching grid kernel"))?;
        Ok(())
    }

    pub(crate) fn adjoint(&self, data: &[Complex<f64>]) -> Result<Vec<f64>> {
        let values: Vec<_> = data.iter().map(|z| double2 { x: z.re, y: z.im }).collect();
        Ok(self.apply(&values, false)?.iter().map(|z| z.x).collect())
    }

    pub(crate) fn forward(&self, sky: &[f64]) -> Result<Vec<Complex<f64>>> {
        let values: Vec<_> = sky.iter().map(|&x| double2 { x, y: 0. }).collect();
        Ok(self.apply(&values, true)?.iter().map(|z| Complex::new(z.x, z.y)).collect())
    }
}
