//! Synthetic byte patterns. External comparisons are described in docs/BASEBAND.md.
use doppio_core::{Epoch, Utc};
use doppio_io::baseband::{Channel, Format, Header, Reader};
use std::io::Cursor;

const HIGH: f32 = 3.316_505;
const VDIF: Format = Format::Vdif;
const MARK: Format = Format::Mark5b { channels: 4, reference_mjd: 60000 };

fn words(fields: [u32; 4]) -> Vec<u8> {
    fields.into_iter().flat_map(u32::to_le_bytes).collect()
}

// One frame of 8 samples per channel, four channels, 4 frames/s at 32 Hz.
// Repeating the byte 1110_0100 gives 0, 1, 2 and 3 in increasing VDIF channel order.
fn vdif(frame: u32, thread: u32, byte: u8) -> Vec<u8> {
    let mut data = words([0, (48 << 24) | frame, (2 << 24) | 5, (1 << 26) | (thread << 16) | 0x4142]);
    data.resize(32, 0);
    data.resize(40, byte);
    data
}

fn mark(frame: u32, time: u32, frac_crc: u32) -> Vec<u8> {
    let mut bytes = words([0xabad_deed, 0xbead_0000 | frame, time, frac_crc]);
    bytes.resize(10016, 0xe4);
    bytes
}

#[test]
fn vdif_bits_follow_the_logical_streams() {
    let mut r = Reader::new(Cursor::new(vdif(3, 7, 0xe4)), VDIF, 32).unwrap();
    let s = r.stats();
    assert_eq!(s.frames_per_second, 4);
    assert_eq!(s.first.station.to_be_bytes(), *b"AB");
    assert_eq!(s.first.channels, 4);
    assert_eq!(s.first.thread, 7);
    assert_eq!(s.start, Epoch::parse("2024-01-01T00:00:00.75").unwrap());
    assert_eq!(s.end.since(s.start), 0.25);
    let a = s.start;
    let selected = [0, 2, 3, 1].map(|i| Channel::new(7, i));
    let data = r.read_many(&selected, a, 8).unwrap();
    for (channel, level) in data.iter().zip([-HIGH, 1., HIGH, -1.]) {
        assert_eq!(channel.values, vec![level; 8]);
        assert_eq!(channel.valid, vec![true; 8]);
    }
    // A non-adjacent bit selection, and a subrange that ends off the recording.
    let swapped = Channel { thread: 7, sign: 0, magnitude: 7 };
    let s = r.read(swapped, a.shift(6.1 / 32.), 4).unwrap();
    assert_eq!(s.values, [-1., -1., 0., 0.]);
    assert_eq!(s.valid, [true, true, false, false]);
    for bad in [
        Channel::new(7, 4),
        Channel::new(6, 0),
        Channel::new(7, u16::MAX),
        Channel { sign: 1, magnitude: 1, ..swapped },
    ] {
        assert!(r.read(bad, a, 1).is_err());
    }
    assert!(r.read(swapped, Epoch::new(60000, f64::NAN), 1).is_err());
    assert_eq!(r.read(swapped, Epoch::new(i32::MIN, 0.), 1).unwrap().valid, [false]);
    assert!(r.read(swapped, a, usize::MAX).is_err());
}

#[test]
fn single_channel_vdif_at_arbitrary_sample_offsets() {
    // All 256 packed bytes in a single VDIF thread.
    let mut bytes = words([0, 48 << 24, 36, 1 << 26]);
    bytes.resize(32, 0);
    bytes.extend(0..=u8::MAX);
    let mut r = Reader::new(Cursor::new(bytes), VDIF, 1024).unwrap();
    let expected: Vec<_> = (0..1024).map(|i| [-HIGH, -1., 1., HIGH][((i / 4) >> (2 * (i % 4))) & 3]).collect();
    for i in 0..4 {
        let start = r.stats().start.shift(i as f64 / 1024.);
        for count in [1, 2, 3, 1017, 1024 - i] {
            let data = r.read(Channel::new(0, 0), start, count).unwrap();
            assert_eq!(data.values, expected[i..i + count], "offset {i}, count {count}");
        }
    }
}

#[test]
fn clock_leap_and_legacy_headers() {
    // July to December 2016 had 184 days followed by an extra UTC second.
    let legacy = |sec: u32, epoch: u32| {
        let mut v = words([(1 << 30) | sec, epoch << 24, 3, 1 << 26]);
        v.resize(24, 0xe4);
        v
    };
    let bytes = [legacy(184 * 86400, 33), legacy(0, 34)].concat();
    let mut r = Reader::new(Cursor::new(bytes), VDIF, 32).unwrap();
    let st = r.stats();
    assert_eq!(st.start, Epoch::parse("2016-12-31T23:59:60").unwrap());
    assert_eq!(st.end, Epoch::parse("2017-01-01T00:00:01").unwrap());
    assert_eq!(st.missing, 0);
    let z = r.read(Channel::new(0, 0), st.start.shift(0.875), 8).unwrap();
    assert_eq!(z.values, [-HIGH, -1., 1., HIGH].repeat(2));
    assert!(z.valid.iter().all(|v| *v));
}

#[test]
fn interleaving_reordering_invalid_and_ambiguous_frames() {
    let mut bad = vdif(3, 0, 0xe4);
    bad[3] |= 0x80;
    let data = [
        vdif(2, 1, 255),
        vdif(0, 0, 0),
        vdif(0, 1, 0),
        vdif(1, 1, 0),
        vdif(2, 0, 255),
        bad,
        vdif(3, 1, 255),
        vdif(1, 1, 255),
    ]
    .concat();
    let mut r = Reader::new(Cursor::new(data), VDIF, 32).unwrap();
    let st = r.stats();
    assert_eq!(st.threads, [0, 1]);
    assert_eq!((st.frames, st.duplicates, st.invalid, st.missing), (8, 1, 1, 1));
    assert_eq!(st.first.frame, 2);
    let start = st.start;
    let a = Channel::new(0, 0);
    let b = Channel::new(1, 0);
    let z = r.read_many(&[a, b], start.shift(-1. / 32.), 34).unwrap();
    assert_eq!(z[0].valid[1..9], [true; 8]);
    assert_eq!(z[0].values[1..9], [-HIGH; 8]);
    assert_eq!(z[0].values[17..25], [HIGH; 8]);
    assert_eq!(z[1].values[17..33], [HIGH; 16]);
    assert_eq!(z[0].valid[25..], [false; 9]);
    for row in z {
        assert!(!row.valid[0] && !row.valid[33]);
        assert_eq!(row.valid[9..17], [false; 8]);
        assert!(row.valid.iter().zip(&row.values).all(|(ok, value)| *ok == (*value != 0.)));
    }
}

#[test]
fn seek_through_a_buffer_boundary_and_non_monotonic_reads() {
    // More than 1 MiB. Delay processing advances by blocks, often with
    // sub-frame overlap. Exercise seeking back across the read-ahead buffer.
    let mut bytes = Vec::new();
    for i in 0..32_768 {
        bytes.extend(vdif(i, 0, (i % 4) as u8));
    }
    let mut r = Reader::new(Cursor::new(bytes), VDIF, 8 * 32_768).unwrap();
    let t = r.stats().start;
    let channel = Channel::new(0, 0);
    for frame in [32766, 0, 26091, 7, 1, 32765] {
        let seek = t.shift(f64::from(frame * 8 + 6) / f64::from(8 * 32768));
        let row = r.read(channel, seek, 5).unwrap();
        let expected = |i: usize| [-HIGH, -1., 1., HIGH][i % 4];
        let (a, b) = (expected(frame as usize), expected(frame as usize + 1));
        assert_eq!(row.values, [a, a, b, b, b]);
        assert_eq!(row.valid, [true; 5]);
    }
}

#[test]
fn mark5b_day_rollover_crc_and_stream_order() {
    // CRC remainders for 999 86399 .0000 and 000 00000 .0000.
    let bytes = [mark(0, 0x9998_6399, 0x3735), mark(0, 0, 0)].concat();
    let mut r = Reader::new(Cursor::new(bytes), MARK, 10_000).unwrap();
    let start = r.stats().start;
    assert_eq!(start, Epoch::<Utc>::new(59999, 86399.));
    assert_eq!(r.stats().end, Epoch::<Utc>::new(60000, 1.));
    let channels = [0, 1, 2, 3].map(Channel::mark5b);
    for (row, v) in r.read_many(&channels, start.shift(0.9999), 2).unwrap().iter().zip([-HIGH, 1., -1., HIGH]) {
        assert_eq!(row.values, [v; 2]);
        assert_eq!(row.valid, [true; 2]);
    }
    let mut bad = mark(0, 0x9998_6399, 0x3735);
    bad[12] ^= 1;
    assert!(Header::parse(&bad, MARK).unwrap_err().to_string().contains("CRC"));
    let mut bad = mark(0, 0x9998_6399, 0x3735);
    bad[9] |= 0xf0;
    assert!(Header::parse(&bad, MARK).unwrap_err().to_string().contains("BCD"));
    assert!(Header::parse(&mark(0, 0x0008_6400, 0x53d1), MARK).is_err());
    assert!(Header::parse(&mark(0, 0, 0), Format::Mark5b { channels: 8, reference_mjd: 60500 }).is_err());
}

#[test]
fn mark5b_tracks_fraction_with_frame_number_and_masks_fill() {
    // 6400 frames/s, so frame 1 starts at 156.25 us although its timestamp
    // stores only 0.0001 s. A pair of fill words erases 8 samples, not a
    // lone occurrence. Mark the next whole frame as test-vector data.
    let mut f = mark(1, 0, 0x0001_8005);
    for i in [0, 2, 3] {
        f[16 + i * 4..20 + i * 4].copy_from_slice(&0x1122_3344u32.to_le_bytes())
    }
    let mut r = Reader::new(Cursor::new([f, mark(0x8002, 0, 0x0001_8005)].concat()), MARK, 64_000_000).unwrap();
    let s = r.stats();
    assert_eq!((s.missing, s.invalid, s.frames_per_second), (0, 1, 6400));
    let start = s.start;
    assert!((start.sec() - 0.00015625).abs() < 1e-12);
    let ch = Channel::mark5b(0);
    let data = r.read(ch, start, 10010).unwrap();
    assert!(data.valid[..8].iter().all(|v| *v));
    assert_eq!(data.valid[8..16], [false; 8]);
    assert!(data.valid[16..10000].iter().all(|v| *v));
    assert_eq!(data.valid[10000..], [false; 10]);
    // Starting halfway through the second fill word still masks the remaining data.
    let window = r.read(ch, start.shift(14. / 64e6), 4).unwrap();
    assert_eq!(window.valid, [false, false, true, true]);
    assert_eq!(window.values, [0., 0., -HIGH, -HIGH]);
}

#[test]
fn bad_headers_input_and_rates_are_errors() {
    assert!(Header::parse(&[0; 15], VDIF).is_err());
    assert!(Header::parse(&[0; 32], VDIF).is_err());
    assert!(Header::parse(&[0; 16], MARK).is_err());
    assert!(Header::parse(&mark(0, 0, 0), Format::Mark5b { channels: 3, reference_mjd: 60000 }).is_err());
    assert!(Reader::new(Cursor::new(vec![]), VDIF, 32).is_err());
    let good = vdif(0, 0, 0);
    for (at, x) in [(15, 0x84), (15, 0), (19, 0xab), (11, 31), (11, 64), (11, 6), (8, 4)] {
        let mut bad = good.clone();
        bad[at] = x;
        assert!(Header::parse(&bad, VDIF).is_err(), "{at} {x}");
    }
    for hz in [0, 7, 33, u32::MAX - 7] {
        assert!(Reader::new(Cursor::new(&good), VDIF, hz).is_err());
    }
    assert!(Reader::new(Cursor::new(&good[..39]), VDIF, 32).is_err());
    assert!(Reader::new(Cursor::new(vdif(4, 0, 0)), VDIF, 32).is_err());
    for byte in [11, 12] {
        let mut second = good.clone();
        second[byte] ^= 1;
        assert!(Reader::new(Cursor::new([good.clone(), second].concat()), VDIF, 32).is_err());
    }
}
