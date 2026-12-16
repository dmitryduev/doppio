# Reading VLBI baseband

Use `doppio_io::baseband::Reader` on one seekable, frame-aligned recording from one
station. Give it the **real sample rate in Hz per channel** from the observing setup.
The rate must be a whole number of frames per second. A plausible but incorrect rate
can still fit the frame numbers. Check it against the schedule and the frame count.

```rust
use doppio_io::baseband::{Channel, Format, Reader};

let mut r = Reader::new(std::fs::File::open("scan.vdif")?, Format::Vdif, 128_000_000)?;
let start = r.stats().start;
let channels = [Channel::new(1, 0), Channel::new(0, 0)];
let rows = r.read_many(&channels, start, 32768)?;
for channel in rows {
    if channel.valid.iter().all(|ok| *ok) {
        // One complete FFT window in channel.values.
    }
}
```

The reader scans headers once and indexes runs of frame offsets by UTC and thread.
A gap costs no space proportional to its duration. Use bounded reads even if the
index spans a long interval. The output allocates one value and validity flag per
requested sample per channel. `read` selects one channel. `read_many` preserves the
requested order and shares payload reads. Both round the requested start to the
nearest sample and return exactly the requested length, including any missing samples.

## Layout and time

- [VDIF 1.1.1, §§6–10](https://vlbi.org/wp-content/uploads/2019/03/VDIF_specification_Release_1.1.1.pdf).
  Versions 0 and 1, real two-bit little-endian payload, 32-byte or legacy
  16-byte header. Epoch codes
  0–63 mean January 2000 through July 2031. Seconds count through leap seconds.
  `Channel::new(thread, i)` selects zero-based channel `i` within the indicated
  thread. Standard VDIF puts magnitude on stream `2i` and sign on `2i+1`.
  VDIF with Mark 5B payload ordering (EDV 0xab) is unsupported.
- [Mark 5B memo 019](https://www.haystack.mit.edu/wp-content/uploads/2020/07/memo_mark-5_019.pdf).
  Use `Format::Mark5b { channels: 8, reference_mjd: 56821 }` with the actual
  setup and an MJD within 499 days of **every** frame. The 16-byte header of
  each 10016-byte frame carries just the last three MJD digits. A tie at 500
  days is an error. The data have 1, 2, 4, 8 or 16 real two-bit channels.
  `Channel::mark5b(i)` uses sign on stream `2i` and magnitude on `2i+1`, thread 0.
  The reader checks sync, BCD and [time code CRC](https://baseband.readthedocs.io/en/v3.2.1/_modules/baseband/mark5b/header.html).
  It uses the frame number to resolve subsecond timing because the BCD
  fraction has only four digits.

For other wiring use `Channel { thread, sign, magnitude }` with distinct zero-based
bit positions in the simultaneous sample, counted from the least significant bit.
Consult the mode-specific VEX setup for channel IDs, threads, recording streams,
polarisation and frequency. In both formats the code `2 * sign + magnitude`
decodes to −3.316505, −1, +1 or +3.316505 in ascending order.

`Header::parse` inspects just a header. `Header::time` is the whole UTC second.
The sample time of the first sample of that frame is
`h.time.shift(f64::from(h.frame) / f64::from(r.stats().frames_per_second))`.
The index tolerates reordered frames, including an early frame appearing late on
disk. `stats().first` refers to physical order. `start` and exclusive `end` refer
to chronological order across all observed threads.

## Data quality

- Missing samples, reads beyond either edge, VDIF invalid data, Mark 5B test
  vectors and **all** copies of an ambiguous duplicate return `0.0` and
  `valid = false`. Keep the mask when selecting valid FFT windows.
- Two or more adjacent little-endian Mark 5B fill words `0x11223344` in one
  payload also mask the corresponding samples. A single word can occur in noise.
- `frames` counts physical records. `invalid` counts header flags only.
  `duplicates` counts extra copies. `missing` counts absent time slots over
  the common span of the observed threads, including unmatched edges.
  A completely absent thread cannot be inferred. Selecting it returns an error.
- A partial final frame, malformed header, changing geometry or station, or
  frame number outside the configured grid stops indexing. The reader does
  not search for sync in arbitrary byte streams. Split mixed recordings first.

## Independent checks

Run `cargo test -p doppio-io --test baseband` for synthetic byte patterns,
including a leap second, a three-digit MJD rollover, swapped streams, damaged
headers, reordering, duplicates, fill and random access across the buffer boundary.

The following external checks used [Baseband 4.3.0](https://github.com/mhvk/baseband)
and [JIVE's N24L2 workshop recordings](https://archive.jive.eu/sfxc-workshop/n24l2/).
Frame ranges are zero-based and end-exclusive. The data stay outside the repository.

| Input | Frames | MHz per channel | Real samples compared |
|---|---:|---:|---:|
| Baseband `sample.m5b`, 8 channels | all 4 | 32 | 160,000 |
| Baseband `sample.vdif` | all 16 | 32 | 320,000 |
| Baseband `sample_vlbi.vdif` | all 16 | 32 | 320,000 |
| N24L2 No0004 Ef | 0..20 | 64 | 640,000 |
| N24L2 No0004 Cm | 38912..60416 | 128 | 688,128,000 |
| N24L2 No0004 De | 44032..65536 | 128 | 688,128,000 |

All six SHA-256 comparisons matched. To reproduce the comparison, read complete
frames with Baseband in binary mode, sorting by thread, UTC second and frame
number. For each frame hash `frame.data.T.astype('<f4').tobytes()`. Independently
request all channels at each frame time from `Reader`, check every returned flag
and hash each channel's samples as little-endian f32 in order. The De slice has
two absent edge slots on thread 0. Compare only the recorded frames. In N24L2
Cm and De, use 8032 bytes from the headers and the `$THREADS` mapping in
`n24l2.vix` (thread 1 for CH01, thread 0 for CH02). The legacy track description
in `n24l2.vex` gives a conflicting 5032-byte frame length. These scans test real station recordings on a calibrator.
They do not establish spacecraft fringe sensitivity.

The Baseband ARO/CHIME, one-bit, corrupted DRAO and MWA VDIF fixtures were also
checked. Each first header is rejected as complex or a different bit depth.
