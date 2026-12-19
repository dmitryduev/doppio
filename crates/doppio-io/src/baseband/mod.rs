//! Indexed real two-bit VDIF and Mark 5B recordings. The reader borrows or
//! owns any seekable input and never guesses a sample rate from packet order.
//! Select the actual VDIF thread and channel from the correlator setup.
//!
//! ```no_run
//! use doppio_io::baseband::{Channel, Format, Reader};
//! # fn main() -> doppio_core::Result<()> {
//! let mut r = Reader::new(std::fs::File::open("scan.vdif")?, Format::Vdif, 128_000_000)?;
//! let block = r.read(Channel::new(1, 0), r.stats().start, 32768)?;
//! if block.valid.iter().all(|ok| *ok) {
//!     // Transform block.values.
//! }
//! # Ok(()) }
//! ```

mod header;
mod unpack;
pub use header::{Format, Header};
pub use unpack::{Channel, Samples};

use std::collections::{BTreeMap, BTreeSet};
use std::io::{BufReader, Read, Seek, SeekFrom};

use doppio_core::{Epoch, Error, Result, Utc};

/// Recording span across all threads. The first frame on disk need not be the earliest.
#[derive(Debug, Clone)]
pub struct Stats {
    pub first: Header,
    pub start: Epoch<Utc>,
    /// Exclusive end of the last frame.
    pub end: Epoch<Utc>,
    pub threads: Vec<u16>,
    /// Physical records including invalid flags and duplicates.
    pub frames: u64,
    /// Records flagged invalid or marked as test vectors by the header.
    pub invalid: u64,
    /// Records beyond the first at the same thread and instant.
    pub duplicates: u64,
    /// Absent records across the common span of all observed threads.
    pub missing: u64,
    /// Per thread, at the input sample rate.
    pub frames_per_second: u32,
}

// A contiguous recording can span tens of millions of frames. One regular
// run stores the physical stride of a single thread even when interleaved.
struct Run {
    end: i64,
    offset: u64,
    stride: u64,
    valid: bool,
}

#[derive(Default)]
struct Thread {
    runs: BTreeMap<i64, Run>,
    ambiguous: BTreeSet<i64>,
}

impl Thread {
    /// True if we have seen the frame before. Even two "valid" copies may
    /// disagree. Exclude that time slot entirely.
    fn insert(&mut self, tick: i64, offset: u64, valid: bool) -> bool {
        if let Some((&start, run)) = self.runs.range_mut(..=tick).next_back() {
            if tick < run.end {
                self.ambiguous.insert(tick);
                return true;
            }
            if tick == run.end && run.valid == valid {
                let n = (tick - start) as u64;
                if n == 1 {
                    run.stride = offset - run.offset;
                }
                if run.stride.checked_mul(n) == Some(offset - run.offset) {
                    run.end += 1;
                    return false;
                }
            }
        }
        self.runs.insert(tick, Run { end: tick + 1, offset, stride: 0, valid });
        false
    }

    fn payload(&self, tick: i64) -> Option<u64> {
        let (&start, run) = self.runs.range(..=tick).next_back()?;
        if tick >= run.end || !run.valid || self.ambiguous.contains(&tick) {
            return None;
        }
        Some(run.offset + (tick - start) as u64 * run.stride)
    }
}

/// A single station's recording indexed on a uniform time grid per thread.
/// The index keeps byte offsets, never the whole recording in memory.
pub struct Reader<R> {
    source: BufReader<R>,
    stats: Stats,
    threads: BTreeMap<u16, Thread>,
    rate: u32,
    // The last frame is often also needed by the next integration.
    payload: Vec<u8>,
    cached: Option<u64>,
    mark5b: bool,
}

fn bad(detail: impl Into<String>) -> Error {
    Error::parse("baseband recording", detail)
}

fn header<R: Read>(source: &mut R, format: Format, offset: u64) -> Result<Header> {
    let mut bytes = [0u8; 32];
    source.read_exact(&mut bytes[..16])?;
    if format == Format::Vdif && bytes[3] & 64 == 0 {
        source.read_exact(&mut bytes[16..])?;
    }
    Header::parse(&bytes, format).map_err(|e| bad(format!("byte {offset}: {e}")))
}

// Integer frame counting from the first second avoids loss of sample precision
// due to merging a large MJD and a subsecond fraction into a single float.
fn second(epoch: Epoch<Utc>, origin: Epoch<Utc>, fps: i64) -> Result<i64> {
    if !epoch.sec().is_finite() {
        return Err(bad("invalid UTC start time"));
    }
    // TAI can cross midnight even when the UTC date has not changed.
    // Widen before subtracting day numbers to keep extreme requests safe.
    let time = Epoch::<Utc>::new(epoch.day(), epoch.sec().floor()).to_tai();
    let origin = origin.to_tai();
    let days = i64::from(time.day()) - i64::from(origin.day());
    let seconds = days * 86400 + (time.sec() - origin.sec()) as i64;
    seconds.checked_mul(fps).ok_or_else(|| bad("time outside baseband index"))
}

impl<R: Read + Seek> Reader<R> {
    /// Scan the complete, frame-aligned input from byte zero. Supply the
    /// integer sample rate per real channel (Hz), common to all its threads.
    /// A change of format or station requires a new recording.
    pub fn new(mut source: R, format: Format, rate: u32) -> Result<Self> {
        let length = source.seek(SeekFrom::End(0))?;
        if length < 16 || length > i64::MAX as u64 {
            return Err(bad("empty, short or oversized input"));
        }
        source.rewind()?;
        let mut source = BufReader::with_capacity(1 << 20, source);
        let first = header(&mut source, format, 0)?;
        let bytes = u64::from(first.frame_bytes);
        if !length.is_multiple_of(bytes) {
            return Err(bad(format!(
                "incomplete final frame at byte {} ({length} bytes, frame length {bytes})",
                length / bytes * bytes
            )));
        }
        let samples = first.samples_per_frame();
        let limit = if format == Format::Vdif { 1 << 24 } else { 1 << 15 };
        let frames_per_second = rate / samples;
        if rate == 0 || !rate.is_multiple_of(samples) || frames_per_second > limit {
            return Err(bad(format!("incompatible sample rate {rate} Hz for {samples} real samples per frame")));
        }
        let fps = i64::from(frames_per_second);
        let frames = length / bytes;
        let mut threads = BTreeMap::<u16, Thread>::new();
        let mut earliest = i64::MAX;
        let mut latest = i64::MIN;
        let mut invalid = 0;
        let mut duplicates = 0;
        for i in 0..frames {
            let offset = i * bytes;
            let h = if i == 0 { first } else { header(&mut source, format, offset)? };
            if (h.channels, h.header_bytes, h.frame_bytes, h.station)
                != (first.channels, first.header_bytes, first.frame_bytes, first.station)
            {
                return Err(bad(format!("recording geometry or station changes at byte {offset}")));
            }
            if h.frame >= frames_per_second {
                return Err(bad(format!(
                    "frame {} at byte {offset} exceeds the {} Hz frame grid",
                    h.frame, frames_per_second
                )));
            }
            let tick = second(h.time, first.time, fps)? + i64::from(h.frame);
            earliest = earliest.min(tick);
            latest = latest.max(tick);
            invalid += u64::from(h.invalid);
            let entry = threads.entry(h.thread).or_default();
            duplicates += u64::from(entry.insert(tick, offset + u64::from(h.header_bytes), !h.invalid));
            source.seek_relative(i64::from(h.frame_bytes - h.header_bytes))?;
        }
        let slots = (latest + 1 - earliest) as u64;
        let missing = slots.checked_mul(threads.len() as u64).ok_or_else(|| bad("implausible span across threads"))?
            - (frames - duplicates);
        let at =
            |tick: i64| first.time.shift(tick.div_euclid(fps) as f64).shift(tick.rem_euclid(fps) as f64 / fps as f64);
        let stats = Stats {
            first,
            start: at(earliest),
            end: at(latest + 1),
            threads: threads.keys().copied().collect(),
            frames,
            invalid,
            duplicates,
            missing,
            frames_per_second,
        };
        Ok(Self {
            source,
            stats,
            threads,
            rate,
            payload: vec![0; (first.frame_bytes - first.header_bytes) as usize],
            cached: None,
            mark5b: format != Format::Vdif,
        })
    }

    pub fn stats(&self) -> &Stats {
        &self.stats
    }

    /// Hz per real channel.
    pub fn sample_rate(&self) -> u32 {
        self.rate
    }

    /// Read `count` samples beginning at the nearest sample to `start`.
    /// Data outside the recording and unavailable frames have validity false.
    /// An unknown channel or thread is an error.
    pub fn read(&mut self, channel: Channel, start: Epoch<Utc>, count: usize) -> Result<Samples> {
        Ok(self.read_many(&[channel], start, count)?.remove(0))
    }

    /// Read several channels for the same time interval, in caller order,
    /// sharing frame reads. Use bounded chunks for long observations.
    pub fn read_many(&mut self, channels: &[Channel], start: Epoch<Utc>, count: usize) -> Result<Vec<Samples>> {
        let first = self.stats.first;
        let width = u32::from(first.channels) * 2;
        let mut by_thread = BTreeMap::<u16, Vec<(usize, Channel)>>::new();
        for (i, &channel) in channels.iter().enumerate() {
            if !self.threads.contains_key(&channel.thread) {
                return Err(bad(format!("thread {} absent, found {:?}", channel.thread, self.stats.threads)));
            }
            if channel.sign == channel.magnitude || u32::from(channel.sign.max(channel.magnitude)) >= width {
                return Err(bad(format!(
                    "expected distinct sign and magnitude streams in 0..{width}, got {channel:?}"
                )));
            }
            by_thread.entry(channel.thread).or_default().push((i, channel));
        }
        let fps = i64::from(self.stats.frames_per_second);
        let base = second(start, first.time, fps)?;
        let sample = (start.sec().fract() * f64::from(self.rate)).round() as usize;
        let per_frame = first.samples_per_frame() as usize;
        let mut tick = base.checked_add((sample / per_frame) as i64).ok_or_else(|| bad("start time overflow"))?;
        let mut skip = sample % per_frame;
        let mut data = Vec::with_capacity(channels.len());
        for _ in channels {
            let mut values = Vec::new();
            let mut valid = Vec::new();
            values.try_reserve_exact(count).map_err(|_| bad("sample buffer is too large"))?;
            valid.try_reserve_exact(count).map_err(|_| bad("validity buffer is too large"))?;
            values.resize(count, 0.0);
            valid.resize(count, false);
            data.push(Samples { values, valid });
        }
        let mut out = 0;
        while out < count {
            let n = (count - out).min(per_frame - skip);
            for (thread, selected) in &by_thread {
                let Some(offset) = self.threads[thread].payload(tick) else { continue };
                if self.cached != Some(offset) {
                    // Preserve the read-ahead buffer for sequential and lightly reordered frames.
                    let pos = self.cached.take().map(|off| off + self.payload.len() as u64);
                    match pos {
                        Some(pos) => self.source.seek_relative(offset as i64 - pos as i64)?,
                        None => {
                            self.source.seek(SeekFrom::Start(offset))?;
                        }
                    }
                    self.source.read_exact(&mut self.payload)?;
                    self.cached = Some(offset);
                }
                for &(i, channel) in selected {
                    let s = &mut data[i];
                    channel.unpack(&self.payload, first.channels, skip, &mut s.values[out..out + n]);
                    s.valid[out..out + n].fill(true);
                    if self.mark5b {
                        mask_fill(&self.payload, first.channels, skip, s, out, n);
                    }
                }
            }
            out += n;
            skip = 0;
            tick = tick.checked_add(1).ok_or_else(|| bad("read time overflow"))?;
        }
        Ok(data)
    }
}

// The conventional Mark 5B fill word can occur by chance in noise. Require
// a pair and test neighbours even just outside the requested time interval.
fn mask_fill(payload: &[u8], channels: u16, skip: usize, samples: &mut Samples, out: usize, n: usize) {
    let per_word = 16 / usize::from(channels);
    let fill = |word: usize| payload.get(word * 4..word * 4 + 4) == Some(&0x1122_3344_u32.to_le_bytes()[..]);
    for word in skip / per_word..(skip + n).div_ceil(per_word) {
        if fill(word) && ((word > 0 && fill(word - 1)) || fill(word + 1)) {
            let lo = out + (word * per_word).saturating_sub(skip);
            let hi = out + ((word + 1) * per_word - skip).min(n);
            samples.valid[lo..hi].fill(false);
            samples.values[lo..hi].fill(0.0);
        }
    }
}
