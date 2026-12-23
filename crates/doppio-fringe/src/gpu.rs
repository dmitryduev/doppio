//! The dirty image of [`crate::solve`] on the GPU (`--features gpu`; wgpu: Metal, Vulkan or DX12).
//!
//! One invocation per pixel sums `w_b cos(2 pi (u_b l + v_b m + phi_b / 2 pi))` over the baselines, in
//! single precision. The cycles per pixel `u_b * step` are formed on the CPU in double precision and
//! passed in single, so the error of a pixel grows with its distance from the center in turns of
//! phase. Largest |GPU - CPU| over the sum of the weights (the most a peak can be), baselines up to
//! 8000 km in u and v at X band, on Metal: 2e-6 on frifit's grid (200 pixels of 0.1 mas: 11 turns
//! across the half-grid), 3e-5 at 256 pixels of 1 mas (140 turns; `tests/gpu.rs` allows 2e-4), 5e-4
//! at 4000 pixels of 1 mas (2200 turns). The brightest pixel was the same every time.
//!
//! The image is one storage buffer: with wgpu's default limits (128 MiB a binding) at most 5792 x
//! 5792 pixels; a larger grid is an error.

use crate::solve::EpochPhases;
use doppio_core::{Error, Result};
use std::f64::consts::PI;
use wgpu::util::DeviceExt;

const SHADER: &str = r#"
struct Params { n: u32, nb: u32, half: f32, pad: u32 };
struct Baseline { u: f32, v: f32, p: f32, w: f32 };
@group(0) @binding(0) var<uniform> params: Params;
@group(0) @binding(1) var<storage, read> bl: array<Baseline>;
@group(0) @binding(2) var<storage, read_write> img: array<f32>;

@compute @workgroup_size(16, 16)
fn main(@builtin(global_invocation_id) id: vec3<u32>) {
    let l = id.x;
    let m = id.y;
    if (l >= params.n || m >= params.n) { return; }
    let dl = f32(l) - params.half;
    let dm = f32(m) - params.half;
    var acc = 0.0;
    for (var b = 0u; b < params.nb; b = b + 1u) {
        let s = bl[b].u * dl + bl[b].v * dm + bl[b].p;
        // reduce to [-0.5, 0.5) cycles before the cosine: f32 cos loses accuracy for large arguments
        let f = s - round(s);
        acc = acc + bl[b].w * cos(6.2831853071795864 * f);
    }
    img[l * params.n + m] = acc;
}
"#;

/// A GPU device with the dirty-image pipeline compiled.
pub struct Gpu {
    device: wgpu::Device,
    queue: wgpu::Queue,
    pipeline: wgpu::ComputePipeline,
    /// Adapter name and backend, for the record.
    pub adapter: String,
}

impl Gpu {
    /// The default adapter (high performance), or an error if there is none.
    pub fn new() -> Result<Gpu> {
        let instance = wgpu::Instance::new(wgpu::InstanceDescriptor::new_without_display_handle());
        let adapter = pollster::block_on(instance.request_adapter(&wgpu::RequestAdapterOptions {
            power_preference: wgpu::PowerPreference::HighPerformance,
            ..Default::default()
        }))
        .map_err(|e| Error::Missing(format!("GPU adapter: {e}")))?;
        let info = adapter.get_info();
        let (device, queue) = pollster::block_on(adapter.request_device(&wgpu::DeviceDescriptor::default()))
            .map_err(|e| Error::Missing(format!("GPU device: {e}")))?;
        let module = device.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("dirty image"),
            source: wgpu::ShaderSource::Wgsl(SHADER.into()),
        });
        let pipeline = device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
            label: Some("dirty image"),
            layout: None,
            module: &module,
            entry_point: Some("main"),
            compilation_options: Default::default(),
            cache: None,
        });
        Ok(Gpu { device, queue, pipeline, adapter: format!("{} ({:?})", info.name, info.backend) })
    }

    /// [`crate::solve::dirty_image`], computed on the GPU.
    pub fn dirty_image(&self, n: usize, e: &EpochPhases, step: f64) -> Result<Vec<f64>> {
        let bl: Vec<[f32; 4]> =
            e.uv.iter()
                .zip(&e.phase)
                .zip(&e.weight)
                .map(|((uv, p), w)| [(uv[0] * step) as f32, (uv[1] * step) as f32, (p / (2.0 * PI)) as f32, *w as f32])
                .collect();
        let d = &self.device;
        // beyond its limits wgpu does not return an error: it panics
        let size = (n as u64).saturating_mul(n as u64).saturating_mul(4);
        if n == 0 || size > d.limits().max_storage_buffer_binding_size {
            return Err(Error::out_of_range("GPU dirty image", format!("{n} x {n} pixels: 1 to 5792 a side")));
        }
        if bl.is_empty() {
            return Ok(vec![0.0; n * n]);
        }
        // the shader's Params: n, nb, half (f32), pad
        let params = [n as u32, bl.len() as u32, ((n / 2) as f32).to_bits(), 0];
        let ubuf = d.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: None,
            contents: bytemuck::cast_slice(&params),
            usage: wgpu::BufferUsages::UNIFORM,
        });
        let bbuf = d.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: None,
            contents: bytemuck::cast_slice(&bl),
            usage: wgpu::BufferUsages::STORAGE,
        });
        let obuf = d.create_buffer(&wgpu::BufferDescriptor {
            label: None,
            size,
            usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC,
            mapped_at_creation: false,
        });
        let rbuf = d.create_buffer(&wgpu::BufferDescriptor {
            label: None,
            size,
            usage: wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        let bind = d.create_bind_group(&wgpu::BindGroupDescriptor {
            label: None,
            layout: &self.pipeline.get_bind_group_layout(0),
            entries: &[
                wgpu::BindGroupEntry { binding: 0, resource: ubuf.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 1, resource: bbuf.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 2, resource: obuf.as_entire_binding() },
            ],
        });
        let mut enc = d.create_command_encoder(&wgpu::CommandEncoderDescriptor::default());
        {
            let mut pass = enc.begin_compute_pass(&wgpu::ComputePassDescriptor::default());
            pass.set_pipeline(&self.pipeline);
            pass.set_bind_group(0, &bind, &[]);
            let groups = (n as u32).div_ceil(16);
            pass.dispatch_workgroups(groups, groups, 1);
        }
        enc.copy_buffer_to_buffer(&obuf, 0, &rbuf, 0, size);
        self.queue.submit([enc.finish()]);
        let slice = rbuf.slice(..);
        let (tx, rx) = std::sync::mpsc::channel();
        slice.map_async(wgpu::MapMode::Read, move |r| {
            let _ = tx.send(r);
        });
        d.poll(wgpu::PollType::wait_indefinitely()).map_err(|e| Error::Other(format!("GPU: {e}")))?;
        rx.recv().map_err(|e| Error::Other(format!("GPU: {e}")))?.map_err(|e| Error::Other(format!("GPU: {e}")))?;
        let out: Vec<f64> = {
            let view = slice.get_mapped_range().map_err(|e| Error::Other(format!("GPU: {e}")))?;
            bytemuck::cast_slice::<u8, f32>(&view).iter().map(|v| f64::from(*v)).collect()
        };
        rbuf.unmap();
        Ok(out)
    }
}
