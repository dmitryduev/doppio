//! Robustness: truncated and corrupted copies of the real samples must give `Err` (or a consistent
//! `Ok`), never a panic, an out-of-bounds slice or an arithmetic overflow (tests run with overflow
//! checks on). A little deterministic fuzzing, not a proof.

mod common;
use common::*;
use doppio_core::{Epoch, Utc};
use doppio_io::experiment::ClockRateUnit;
use doppio_io::ramp::{OnboardRamp, parse_sc_freq};
use doppio_io::text::{parse_sexagesimal, parse_vex_epoch};
use doppio_io::{DelTable, Experiment, Fdets, MarsL2, Odf, UplinkTable, Vex};

/// xorshift64*: deterministic, no dependency.
struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }
    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }
}

/// `count` variants of `bytes`: truncations at evenly spread and at random lengths, single- and
/// multi-byte corruptions, deleted and duplicated chunks.
fn variants(bytes: &[u8], count: usize, seed: u64) -> Vec<Vec<u8>> {
    let mut rng = Rng(seed | 1);
    let n = bytes.len();
    let mut out: Vec<Vec<u8>> = (0..count / 4).map(|k| bytes[..k * n / (count / 4)].to_vec()).collect();
    while out.len() < count {
        let mut v = bytes.to_vec();
        match rng.below(5) {
            0 => v.truncate(rng.below(n)),
            1 => v[rng.below(n)] = rng.next() as u8,
            2 => (0..8).for_each(|_| v[rng.below(n)] ^= 1 << rng.below(8)),
            3 => {
                let (a, len) = (rng.below(n), rng.below(200));
                v.drain(a..(a + len).min(n));
            }
            _ => {
                let (a, len) = (rng.below(n), rng.below(200));
                let chunk = v[a..(a + len).min(n)].to_vec();
                v.splice(a..a, chunk);
            }
        }
        out.push(v);
    }
    out
}

fn lossy(bytes: &[u8]) -> String {
    String::from_utf8_lossy(bytes).into_owned()
}

#[test]
fn vex_never_panics() {
    let (mut ok, mut err) = (0, 0);
    for name in ["n08c1.vix", "em081c.vex"] {
        for v in variants(&data(name), 300, 0x5EED_0001) {
            match Vex::parse(&lossy(&v)).and_then(|vex| Experiment::from_vex(&vex, ClockRateUnit::UsecPerSec)) {
                Ok(e) => {
                    // whatever parsed must be usable
                    for sc in &e.scans {
                        let _ = sc.stations.iter().filter(|x| e.setup(&sc.mode, &x.code).is_ok()).count();
                    }
                    ok += 1;
                }
                Err(e) => {
                    assert!(!e.to_string().is_empty());
                    err += 1;
                }
            }
        }
    }
    println!("VEX: {ok} variants still parsed, {err} rejected");
    assert!(err > 100, "truncated VEX files must be rejected ({err})");
    // a file cut anywhere but at its very end is never accepted silently
    let full = text("n08c1.vix");
    for cut in (0..full.len() - 200).step_by(997) {
        assert!(Experiment::parse(&full[..cut]).is_err(), "cut at {cut}");
    }
}

#[test]
fn delay_table_never_panics() {
    let good = data("EC094A_Ef.del");
    let (mut ok, mut err) = (0, 0);
    for v in variants(&good, 600, 0x5EED_0002) {
        match DelTable::parse(&v) {
            Ok(t) => {
                // a table that parsed can be written back (unless a corrupted row now looks like a
                // terminator or the station code is not printable) and then re-reads identically
                if let Ok(bytes) = t.to_bytes(false) {
                    let again = DelTable::parse(&bytes).unwrap();
                    assert_eq!(again.scans.len(), t.scans.len());
                }
                ok += 1;
            }
            Err(_) => err += 1,
        }
    }
    println!("del: {ok} variants parsed, {err} rejected");
    // every proper truncation is detected, except a cut exactly at the end of a scan block
    let table = DelTable::parse(&good).unwrap();
    let mut boundaries = vec![15];
    for sc in &table.scans {
        boundaries.push(boundaries.last().unwrap() + 81 + 81 + 4 + 56 * (sc.len() + 1));
    }
    assert_eq!(*boundaries.last().unwrap(), good.len());
    for cut in 0..good.len() {
        assert_eq!(DelTable::parse(&good[..cut]).is_ok(), boundaries.contains(&cut), "cut at {cut}");
    }
}

#[test]
fn odf_never_panics() {
    let (mut ok, mut err) = (0, 0);
    for name in ["mromagr2013_107_1605xmmmv1.odf", "m00odf0l1a_odf_133630350_00.trimmed.dat"] {
        let good = data(name);
        for v in variants(&good, 400, 0x5EED_0003) {
            match Odf::parse(&v) {
                Ok(odf) => {
                    let _ = (0..odf.doppler.len()).filter(|&i| odf.doppler.sky_frequency(i).is_ok()).count();
                    let _ = odf.ramps.iter().filter(|g| g.ramp().is_ok()).count();
                    ok += 1;
                }
                Err(_) => err += 1,
            }
        }
        // truncation: only whole records up to and including the end-of-file group form a valid file
        let eof = good.chunks(36).position(|r| r[..4] == [0xff; 4] && r[16..24] == [0; 8]).unwrap();
        for cut in (0..good.len()).step_by(7) {
            let valid = cut.is_multiple_of(36) && cut >= (eof + 1) * 36;
            assert_eq!(Odf::parse(&good[..cut]).is_ok(), valid, "{name} cut at {cut}");
        }
    }
    println!("ODF: {ok} variants parsed, {err} rejected");
}

#[test]
fn text_tables_never_panic() {
    let mut counts = Vec::new();
    for (name, seed) in [
        ("ramp.mex", 4u64),
        ("ramp1w.vex", 5),
        ("sc.freq", 6),
        ("m63odfxl02_dpx_133630348_00.tab", 7),
        ("m32icl1l02_d1x_133630120_00.tab", 8),
        ("Fdets.mex2013.12.28.Ht.complete.r2i.txt", 9),
    ] {
        let (mut ok, mut err) = (0, 0);
        for v in variants(&data(name), 300, 0x5EED_0000 + seed) {
            let t = lossy(&v);
            let parsed = match seed {
                4 => UplinkTable::parse(&t).map(|u| {
                    let probe: Epoch<Utc> = Epoch::parse("2013-12-29T07:09:00").unwrap();
                    let _ = (u.row_at(probe, false).is_ok(), u.row_at(probe, true).is_ok());
                    let _ = u.stations().iter().filter(|st| u.ramp(st).is_ok()).count();
                }),
                5 => OnboardRamp::parse(&t).map(|r| {
                    let _ = r.freq(r.start[0]);
                }),
                6 => parse_sc_freq(&t).map(|_| ()),
                7 | 8 => MarsL2::parse(&t).map(|_| ()),
                _ => Fdets::parse(&t).map(|f| {
                    let _ = f.sky_frequency(0);
                }),
            };
            match parsed {
                Ok(()) => ok += 1,
                Err(_) => err += 1,
            }
        }
        counts.push((name, ok, err));
    }
    println!("text tables (parsed, rejected): {counts:?}");
    // a cut in the middle of a row is always caught in the fixed-layout tables
    let l2 = text("m63odfxl02_dpx_133630348_00.tab");
    assert!(MarsL2::parse(&l2[..268 * 10 + 100]).is_err());
    let fd = text("Fdets.mex2013.12.28.Ht.complete.r2i.txt");
    assert!(Fdets::parse(&fd[..fd.len() - 30]).is_err());
}

#[test]
fn scalars_never_panic() {
    let mut rng = Rng(0x5EED_000A);
    let alphabet = b"0123456789+-.:hdmsy'\" e\tnainf";
    for _ in 0..20_000 {
        let text: String = (0..rng.below(24)).map(|_| alphabet[rng.below(alphabet.len())] as char).collect();
        if let Ok(v) = parse_sexagesimal(&text) {
            assert!(v.is_finite(), "{text:?} -> {v}");
        }
        if let Ok(e) = parse_vex_epoch(&text) {
            assert!((15_000..125_000).contains(&e.day()) && (0.0..86_400.0).contains(&e.sec()), "{text:?}");
        }
    }
    // absurd but well-formed numbers
    for bad in ["99999999999999999999y001d", "2013y999999999d", "2013y001d99999999999h", "2013y001d00h00m1e300s"] {
        assert!(parse_vex_epoch(bad).is_err(), "{bad}");
    }
    assert!(parse_sexagesimal("99999999999999999999999999999999999999 0 0").unwrap().is_finite());
}
