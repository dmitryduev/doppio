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

impl Channel {
    pub(super) fn unpack(self, payload: &[u8], channels: u16, start: usize, output: &mut [f32]) {
        let stride = usize::from(channels) * 2;
        let bit = |i: usize| (payload[i / 8] >> (i % 8)) & 1;
        for (k, sample) in output.iter_mut().enumerate() {
            let offset = (start + k) * stride;
            let code = 2 * bit(offset + usize::from(self.sign)) + bit(offset + usize::from(self.magnitude));
            *sample = LEVELS[usize::from(code)];
        }
    }
}
