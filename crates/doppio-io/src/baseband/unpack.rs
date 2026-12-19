//! Quantizer codes in sample order, least significant stream first.

/// Bit stream numbers are zero-based within each simultaneous set of samples.
/// The high bit of the offset-binary code is `sign` in both formats.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Channel {
    pub thread: u16,
    pub sign: u16,
    pub magnitude: u16,
}

impl Channel {
    /// A standard VDIF channel within one thread (both zero-based).
    pub fn new(thread: u16, index: u16) -> Self {
        // An out-of-range index saturates both positions to the same bit.
        // Channel validation will reject it instead of wrapping to channel 0.
        let magnitude = index.saturating_mul(2);
        Self { thread, sign: magnitude.saturating_add(1), magnitude }
    }

    /// Mark 5B with the sign on an even stream and magnitude on the following odd stream.
    pub fn mark5b(index: u16) -> Self {
        let ch = Self::new(0, index);
        Self { thread: 0, sign: ch.magnitude, magnitude: ch.sign }
    }
}

/// The validity mask follows the sample grid. A zero is a placeholder for
/// unavailable data, never a valid quantizer output.
#[derive(Debug, Clone)]
pub struct Samples {
    pub values: Vec<f32>,
    pub valid: Vec<bool>,
}

/// Relative output levels of the four-state sampler, matching Baseband's
/// conventional high state for optimally sampled Gaussian noise.
const LEVELS: [f32; 4] = [-3.316_505, -1.0, 1.0, 3.316_505];

// A single-channel VDIF thread packs four consecutive samples per byte.
// Keep the table small enough to stay hot even with overlapping FX windows.
static QUADS: [[f32; 4]; 256] = {
    let mut table = [[0.; 4]; 256];
    let mut i = 0;
    while i < table.len() {
        table[i] = [LEVELS[i & 3], LEVELS[(i >> 2) & 3], LEVELS[(i >> 4) & 3], LEVELS[i >> 6]];
        i += 1;
    }
    table
};

fn unpack_single(payload: &[u8], start: usize, output: &mut [f32]) {
    let bytes = &payload[start / 4..];
    let first = &QUADS[usize::from(bytes[0])][start % 4..];
    let (head, rest) = output.split_at_mut(first.len().min(output.len()));
    head.copy_from_slice(&first[..head.len()]);
    let (groups, tail) = rest.as_chunks_mut::<4>();
    for (group, &byte) in groups.iter_mut().zip(&bytes[1..]) {
        *group = QUADS[usize::from(byte)];
    }
    if !tail.is_empty() {
        let last = &QUADS[usize::from(bytes[1 + groups.len()])];
        tail.copy_from_slice(&last[..tail.len()]);
    }
}

impl Channel {
    pub(super) fn unpack(self, payload: &[u8], channels: u16, start: usize, output: &mut [f32]) {
        if (channels, self.sign, self.magnitude) == (1, 1, 0) {
            return unpack_single(payload, start, output);
        }
        let stride = usize::from(channels) * 2;
        let bit = |i: usize| (payload[i / 8] >> (i % 8)) & 1;
        for (k, sample) in output.iter_mut().enumerate() {
            let offset = (start + k) * stride;
            let code = 2 * bit(offset + usize::from(self.sign)) + bit(offset + usize::from(self.magnitude));
            *sample = LEVELS[usize::from(code)];
        }
    }
}
