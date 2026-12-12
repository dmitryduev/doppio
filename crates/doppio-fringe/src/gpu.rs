//! The dirty image of [`crate::solve`] on the GPU (`--features gpu`; wgpu: Metal, Vulkan or DX12).
//!
//! One invocation per pixel sums `w_b cos(2 pi (u_b l + v_b m + phi_b / 2 pi))` over the baselines, in
//! single precision. The cycle counts are formed on the CPU in double precision and passed as
//! `u_b * step` per pixel, so the f32 error stays near 1e-6 cycles for baselines up to the Earth's
//! diameter at X band (`tests/gpu.rs` compares with [`crate::solve::dirty_image`]).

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

#[repr(C)]
#[derive(Clone, Copy, bytemuck::Pod, bytemuck::Zeroable)]
struct Params {
    n: u32,
    nb: u32,
    half: f32,
    pad: u32,
}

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
        if bl.is_empty() {
            return Ok(vec![0.0; n * n]);
        }
        let d = &self.device;
        let params = Params { n: n as u32, nb: bl.len() as u32, half: (n / 2) as f32, pad: 0 };
        let ubuf = d.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: None,
            contents: bytemuck::bytes_of(&params),
            usage: wgpu::BufferUsages::UNIFORM,
        });
        let bbuf = d.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: None,
            contents: bytemuck::cast_slice(&bl),
            usage: wgpu::BufferUsages::STORAGE,
        });
        let size = (n * n * 4) as u64;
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
