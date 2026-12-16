//! Small, hand-built records in the layout of output_header.h. No recorded data.
use doppio_core::{Epoch, Utc};
use doppio_io::sfxc::{Pol::*, Reader, Sideband::*};

fn header(layout: usize) -> Vec<u8> {
    let mut file = vec![0; layout];
    if layout >= 92 {
        file[84..86].copy_from_slice(&3_i16.to_le_bytes());
        file[86..88].copy_from_slice(&(layout as i16).to_le_bytes());
        file[88..90].copy_from_slice(&2_i16.to_le_bytes());
        file[90..92].copy_from_slice(&(layout as i16 + 9).to_le_bytes());
        file.extend(b"Aa\0Bb\0Cc\0A\0B\0");
    }
    let size = file.len() as i32;
    file[..4].copy_from_slice(&size.to_le_bytes());
    file[4..8].copy_from_slice(b"TEST");
    file[36..38].copy_from_slice(&2024_i16.to_le_bytes());
    file[38..40].copy_from_slice(&366_i16.to_le_bytes());
    for (slot, value) in file[40..].chunks_exact_mut(4).zip([86_399_i32, 4, 250_000, 1]) {
        slot.copy_from_slice(&value.to_le_bytes());
    }
    file[60] = 3;
    file
}

fn append_block(file: &mut Vec<u8>, slice: i32, flags: u8) {
    for word in [slice, 1, 1, 1, 2, 1] {
        file.extend(word.to_le_bytes());
    }
    for uvw in [-2_f64, 3., 1.5] {
        file.extend(uvw.to_le_bytes());
    }
    file.extend([2, 3, 1, 1]);
    for count in [5_i32, 10, 12, 8, 4, 35] {
        file.extend(count.to_le_bytes());
    }
    file.extend([2, 0, flags, 0xff]);
    for n in 1..=5 {
        file.extend((n as f32).to_le_bytes());
        file.extend((n as f32 * -2.).to_le_bytes());
    }
}

#[test]
fn named_and_legacy_headers_and_repeated_slices() {
    for layout in [64, 84, 92, 156] {
        let mut file = header(layout);
        append_block(&mut file, 0, 0);
        append_block(&mut file, 0, 7);
        append_block(&mut file, 5, 255);
        let mut r = Reader::new(file.as_slice()).unwrap();
        let h = r.header();
        assert_eq!(h.experiment, "TEST");
        assert_eq!(h.channels, 4);
        assert_eq!(h.integration, 0.25);
        if layout >= 92 {
            assert_eq!(h.station("Cc").unwrap(), 2);
            assert_eq!(h.sources, ["A", "B"]);
        } else {
            assert!(h.station("Cc").is_err());
            assert!(h.sources.is_empty());
        }
        let first = r.next_block().unwrap().unwrap();
        assert_eq!(first.uvw[0].station, 2);
        assert_eq!(first.uvw[0].source, (layout >= 92).then_some(1));
        assert_eq!(first.uvw[0].metres, [-2., 3., 1.5]);
        let stat = &first.statistics[0];
        assert_eq!((stat.station, stat.frequency, stat.sideband, stat.pol), (2, 3, Upper, L));
        assert_eq!(stat.levels, [5, 10, 12, 8]);
        assert_eq!(stat.invalid, 4);
        assert!(first.ordered([2, 0], 0, Lower, [R, R]).unwrap().is_some());
        let second = r.next_block().unwrap().unwrap();
        assert_eq!(second.start.since(first.start), 0.);
        assert!(second.ordered([2, 0], 0, Upper, [L, L]).unwrap().is_some());
        let third = r.next_block().unwrap().unwrap();
        assert_eq!(third.slice, 5);
        assert_eq!(third.start.since(Epoch::<Utc>::parse("2025-01-01").unwrap()), 0.25);
        assert!(third.ordered([2, 0], 31, Upper, [L, L]).unwrap().is_some());
        assert!(r.next_block().unwrap().is_none());
    }
}

#[test]
fn reversed_baseline_swaps_hands_and_conjugates_without_reordering_bins() {
    let mut file = header(156);
    append_block(&mut file, 3, 0b0001_1101);
    let mut block = Reader::new(file.as_slice()).unwrap().next_block().unwrap().unwrap();
    assert!(block.ordered([0, 2], 3, Upper, [L, R]).unwrap().is_none());
    let mut v = block.ordered([0, 2], 3, Upper, [R, L]).unwrap().unwrap();
    assert_eq!(v.stations, [0, 2]);
    assert_eq!(v.pol, [R, L]);
    assert_eq!(v.weight, 35);
    assert_eq!(v.data.len(), 5);
    assert_eq!(v.data[0], [1., 2.]);
    assert_eq!(v.data[4], [5., 10.]);
    let trial: Vec<_> = v.data.iter().map(|&[x, y]| [-2. * y, 2. * x]).collect();
    let m = v.compare(&trial).unwrap();
    assert_eq!(m.coherence, 1.);
    assert_eq!(m.phase, std::f64::consts::FRAC_PI_2);
    assert_eq!(m.amplitude_ratio, 2.);
    assert_eq!(m.rms, 275_f64.sqrt());
    assert!(v.compare(&trial[..4]).is_err());
    assert!(v.compare(&[[0.; 2]; 5]).is_err());
    assert!(v.compare(&[[f32::INFINITY; 2]; 5]).is_err());
    v.weight = 0;
    assert!(v.compare(&trial).is_err());
    block.visibilities.push(v);
    assert!(block.ordered([0, 2], 3, Upper, [R, L]).is_err());
}

#[test]
fn all_partial_records_fail_and_only_clean_eof_ends_stream() {
    let mut file = header(92);
    let h = file.len();
    append_block(&mut file, 0, 0);
    for end in 0..h {
        assert!(Reader::new(&file[..end]).is_err(), "end {end}");
    }
    assert!(Reader::new(&file[..h]).unwrap().next_block().unwrap().is_none());
    for end in h + 1..file.len() {
        assert!(Reader::new(&file[..end]).unwrap().next_block().is_err(), "end {end}");
    }
}

#[test]
fn reject_bad_counts_dates_offsets_indices_and_values() {
    let mut file = header(156);
    let h = file.len();
    append_block(&mut file, 0, 0);
    for (offset, word) in [
        (0, i32::MAX),
        (36, 2023 | 366 << 16),
        (40, 86400),
        (44, -1),
        (48, 0),
        (52, 2),
        (86, 1000),
        (90, 92),
        (h, -1),
        (h + 4, i32::MAX),
        (h + 16, 3),
        (h + 20, 2),
        (h + 48, 0x01020302),
        (h + 72, -1),
        (h + 76, 0x0400),
        (h + 80, f32::NAN.to_bits() as i32),
    ] {
        let mut bad = file.clone();
        bad[offset..offset + 4].copy_from_slice(&word.to_le_bytes());
        assert!(Reader::new(bad.as_slice()).and_then(|mut r| r.next_block()).is_err(), "offset {offset}");
    }
}
