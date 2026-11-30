//! The complete real products (too large for tests/data). They are looked up under `$DOPPIO_DATA`
//! (default: `data` at the workspace root) with the relative paths of the download area; every test
//! SKIPS with a message when its file is absent. To run them against the downloads:
//! `DOPPIO_DATA=<download area> cargo test -p doppio-io --test full_files`.

mod common;
use common::*;
use doppio_core::{Epoch, Utc};
use doppio_io::odf::{ONE_WAY, THREE_WAY, TWO_WAY};
use doppio_io::{Fdets, MarsL2, Odf};

fn external(relative: &str) -> Option<Vec<u8>> {
    let root =
        std::env::var("DOPPIO_DATA").unwrap_or_else(|_| concat!(env!("CARGO_MANIFEST_DIR"), "/../../data").into());
    let path = std::path::Path::new(&root).join(relative);
    match std::fs::read(&path) {
        Ok(bytes) => Some(bytes),
        Err(_) => {
            eprintln!("SKIP: {} not found (set DOPPIO_DATA)", path.display());
            None
        }
    }
}

fn utc(text: &str) -> Epoch<Utc> {
    Epoch::parse(text).unwrap()
}

/// The whole DSS-63 pass of the GR035 fly-by: ODF vs the MaRS level-2 product made from it.
#[test]
fn full_dss63_pass() {
    let (Some(odf), Some(l2)) = (
        external("mex_mars_odf/m00odf0l1a_odf_133630350_00.dat"),
        external("mex_mars_phobos_2013_363/dsn63/m63odfxl02_dpx_133630348_00.tab"),
    ) else {
        return;
    };
    let odf = Odf::parse(&odf).unwrap();
    let l2 = MarsL2::parse(&String::from_utf8(l2).unwrap()).unwrap();
    let d = &odf.doppler;
    let count = |kind: u8| d.data_type.iter().filter(|&&t| t == kind).count();
    assert_eq!((count(ONE_WAY), count(TWO_WAY), count(THREE_WAY)), (52, 24_091, 8_125));
    assert_eq!((odf.other_data.clone(), odf.ramps[0].segments.len(), l2.len()), (vec![(37, 114)], 27, 13_008));
    assert!(d.valid.iter().all(|&v| v));
    // two-way data: 03:48:20.5 - 07:25:07.5, then again from 08:19:35.5 after the uplink re-acquisition
    let two: Vec<usize> = (0..d.len()).filter(|&i| d.data_type[i] == TWO_WAY).collect();
    let gap = two.windows(2).find(|w| d.time[w[1]].since(d.time[w[0]]) > 1.5).unwrap();
    assert_eq!(
        (d.time[two[0]], d.time[gap[0]], d.time[gap[1]]),
        (utc("2013-12-29T03:48:20.5"), utc("2013-12-29T07:25:07.5"), utc("2013-12-29T08:19:35.5"))
    );

    // index of the two-way record with a given tag (records are 1 s apart within each block)
    let find = |t: Epoch<Utc>| two.binary_search_by(|&i| d.time[i].partial_cmp(&t).unwrap()).ok().map(|k| two[k]);
    let stats = |shift: f64| {
        let diffs: Vec<f64> = (0..l2.len())
            .filter_map(|row| {
                find(l2.utc[row].shift(shift)).map(|i| (d.sky_frequency(i).unwrap() - l2.observed[row]).abs())
            })
            .collect();
        (diffs.len(), diffs.iter().fold(0.0f64, |m, x| m.max(*x)), diffs.iter().sum::<f64>() / diffs.len() as f64)
    };
    let (minus, same, plus) = (stats(-1.0), stats(0.0), stats(1.0));
    println!(
        "level-2 row vs ODF record tagged 1 s earlier / same tag / 1 s later: (matched, max, mean |diff| Hz)\n  {minus:?}\n  {same:?}\n  {plus:?}"
    );
    // same numbers as the Python oracle (fixtures/odf.json, "full_pass_odf_vs_l2")
    assert_eq!((minus.0, same.0, plus.0), (12_820, 12_819, 12_818));
    assert!(minus.1 < 4e-6, "identity to 2 ulp at 8.42 GHz: {}", minus.1);
    close(same.2, 6.480, 1e-3, "mean |diff| with equal tags");
    close(same.1, 26.192, 1e-3, "max |diff| with equal tags");
    close(plus.2, 12.961, 1e-3, "mean |diff| with tags + 1 s");
}

/// Which product has the wrong tags? A model-free answer. From 01:30 to 03:42 UTC the same downlink
/// (New Norcia uplink) was received three-way at DSS-63 (ODF) and two-way at New Norcia (ESA IFMS
/// level 2, an independent time-tagging chain). The difference of the two sky frequencies is the
/// slowly varying topocentric Doppler difference (17.5 - 18.3 kHz) plus whatever fluctuations are NOT
/// common to both stations; spacecraft dynamics and uplink scintillation cancel only if the two
/// series are aligned in time. The roughness (RMS second difference) is smallest for equal tags and
/// symmetric about them, so the ODF tags agree with the IFMS tags: the 1-s offset sits in the
/// DSN-derived level-2 product.
#[test]
fn odf_tags_agree_with_ifms_tags() {
    let Some(odf) = external("mex_mars_odf/m00odf0l1a_odf_133630350_00.dat") else { return };
    let odf = Odf::parse(&odf).unwrap();
    let mut nno = std::collections::HashMap::new();
    for name in ["m32icl1l02_d1x_133630120_00.tab", "m32icl1l02_d1x_133630203_00.tab"] {
        let Some(bytes) = external(&format!("mex_mars_phobos_2013_363/{name}")) else { return };
        let t = MarsL2::parse(&String::from_utf8(bytes).unwrap()).unwrap();
        for i in (0..t.len()).filter(|&i| !t.observed[i].is_nan()) {
            nno.insert((t.utc[i].day(), (t.utc[i].sec() * 1e3).round() as i64), t.observed[i]);
        }
    }
    let d = &odf.doppler;
    let roughness = |shift: f64| {
        // (ODF tag, DSS-63 three-way sky frequency - New Norcia two-way sky frequency at tag + shift)
        let series: Vec<(Epoch<Utc>, f64)> = (0..d.len())
            .filter(|&i| d.data_type[i] == THREE_WAY)
            .filter_map(|i| {
                let t = d.time[i].shift(shift);
                nno.get(&(t.day(), (t.sec() * 1e3).round() as i64))
                    .map(|f| (d.time[i], d.sky_frequency(i).unwrap() - f))
            })
            .collect();
        let second: Vec<f64> =
            series.windows(3).filter(|w| w[2].0.since(w[0].0) == 2.0).map(|w| w[2].1 - 2.0 * w[1].1 + w[0].1).collect();
        let (lo, hi) = series.iter().fold((f64::MAX, f64::MIN), |m, x| (m.0.min(x.1), m.1.max(x.1)));
        (series.len(), lo, hi, (second.iter().map(|x| x * x).sum::<f64>() / second.len() as f64).sqrt())
    };
    let (minus, same, plus) = (roughness(-1.0), roughness(0.0), roughness(1.0));
    println!(
        "DSS-63 three-way minus NNO two-way: (epochs, min Hz, max Hz, RMS second difference Hz)\n  NNO tag - 1 s {minus:?}\n  same tag      {same:?}\n  NNO tag + 1 s {plus:?}"
    );
    assert_eq!(same.0, 7854);
    // the three-way reference frequency convention is right: a smooth 17.5 - 18.4 kHz station difference
    assert!(same.1 > 17_500.0 && same.2 < 18_400.0);
    // aligned: 13.2 mHz; one second off either way: 16.6 mHz (values from the Python oracle run)
    close(same.3, 0.0132, 2e-4, "roughness, equal tags");
    close(minus.3, 0.0166, 2e-4, "roughness, -1 s");
    close(plus.3, 0.0166, 2e-4, "roughness, +1 s");
}

#[test]
fn full_mro_odf() {
    let Some(bytes) = external("odf/mromagr2016_024_1515x43mv1.odf") else { return };
    let odf = Odf::parse(&bytes).unwrap();
    let d = &odf.doppler;
    assert_eq!(
        (odf.label.spacecraft_id, d.len(), odf.ramps[0].station, odf.ramps[0].segments.len()),
        (74, 4086, 43, 94)
    );
    assert!(d.data_type.iter().all(|&t| t == TWO_WAY) && d.rx_station.iter().all(|&s| s == 43));
    assert_eq!(
        (d.time[0], d.observable[0], d.ref_freq[0]),
        (utc("2016-01-24T15:15:07.5"), -303.457_261_085, 7_183_619_303.0)
    );
    // DSS-43 uplink history as a Ramp (93 intervals; the 94th record has zero length)
    let ramp = odf.ramp(43).unwrap();
    assert_eq!(ramp.segments().len(), 93);
    assert!(ramp.freq(d.time[0].shift(-600.0)).is_ok());
}

#[test]
fn full_fdets() {
    for (st, n, last) in [("Ht", 26_103, "2013-12-29T09:32:56.5"), ("Ur", 10_541, "2013-12-29T05:28:28.5")] {
        let Some(bytes) = external(&format!("gr035_fdets/Fdets.mex2013.12.28.{st}.complete.r2i.txt")) else { return };
        let fd = Fdets::parse(&String::from_utf8(bytes).unwrap()).unwrap();
        assert_eq!((fd.len(), fd.time[n - 1], fd.base_freq), (n, utc(last), 8412.0e6));
        // every detection lies in the 8412-8428 MHz channel and the tags increase by whole seconds
        assert!((0..n).all(|i| (0.0..16e6).contains(&fd.freq_detection[i])));
        assert!(fd.time.windows(2).all(|w| w[1].since(w[0]) >= 1.0 && w[1].since(w[0]).fract() == 0.0));
    }
}

#[test]
fn full_new_norcia_l2() {
    for (name, n) in [("m32icl1l02_d1x_133630120_00.tab", 2510), ("m32icl1l02_d1x_133630203_00.tab", 5935)] {
        let Some(bytes) = external(&format!("mex_mars_phobos_2013_363/{name}")) else { return };
        let t = MarsL2::parse(&String::from_utf8(bytes).unwrap()).unwrap();
        assert_eq!(t.len(), n);
        assert!(t.tx_freq.iter().all(|&f| f == 7_166_445_042.992_178)); // one uplink frequency per pass
        let residuals: Vec<f64> = t.residual.iter().copied().filter(|r| r.abs() < 5.0).collect();
        println!(
            "{name}: mean MaRS residual {:.4} Hz over {} rows",
            residuals.iter().sum::<f64>() / residuals.len() as f64,
            residuals.len()
        );
    }
}
