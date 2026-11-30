//! PRIDE frequency detections of GR035 (Hartebeesthoek 15 m and Urumqi) against numpy/astropy
//! (tools/oracle/io_fdets.py).

// number literals below are copied digit for digit from the data files
#![allow(clippy::excessive_precision)]

mod common;
use common::*;
use doppio_core::{Epoch, Utc};
use doppio_io::odf::TWO_WAY;
use doppio_io::{Fdets, Odf};

/// The Ht detections of the ten minutes around the Phobos closest approach (07:04:00.5 - 07:14:00.5)
/// and of the last minute before the coherent downlink is lost (07:24:00.5 - 07:24:56.5).
const FLYBY: &str = "Fdets.mex2013.12.28.Ht.flyby.r2i.txt";

#[test]
fn gr035_detections_match_oracle() {
    let fx = fixture("fdets.json");
    for name in ["Fdets.mex2013.12.28.Ht.complete.r2i.txt", "Fdets.mex2013.12.28.Ur.complete.r2i.txt", FLYBY] {
        let (fd, o) = (Fdets::parse(&text(name)).unwrap(), &fx[name]);
        assert_eq!(
            (fd.station.as_str(), fd.date.as_str(), fd.base_freq),
            (s(&o["station"]), s(&o["date"]), f(&o["base_freq"]))
        );
        assert_eq!(fd.integration, None); // these files do not state dT
        assert_eq!(fd.len(), arr(&o["rows"]).len());
        for (i, row) in arr(&o["rows"]).iter().enumerate() {
            same_epoch(fd.time[i], &row["time"], 0.0, "time tag"); // x.500 s: exact in binary
            // decimal text -> nearest double on both sides: identical
            assert_eq!(fd.snr[i], f(&row["snr"]));
            assert_eq!(fd.spectral_max[i], f(&row["spectral_max"]));
            assert_eq!(fd.freq_detection[i], f(&row["freq_detection"]));
            assert_eq!(fd.doppler_noise[i], f(&row["doppler_noise"]));
            // Sky frequency: the oracle adds base and detection in exact decimal arithmetic and rounds
            // once; we add two doubles. At 8.42 GHz one ulp is 1.9e-6 Hz, so allow 2e-6 Hz
            // (the detection noise is ~1e-2 Hz).
            close(fd.sky_frequency(i), f(&row["sky"]), 2e-6, "sky frequency");
        }
    }
}

/// First rows as printed in the files.
#[test]
fn first_rows() {
    let ht = Fdets::parse(&text("Fdets.mex2013.12.28.Ht.complete.r2i.txt")).unwrap();
    assert_eq!((ht.station.as_str(), ht.base_freq, ht.len()), ("Ht", 8412.00e6, 200));
    assert_eq!(format!("{}", ht.time[0]), "2013-12-28T22:57:02.500 UTC");
    assert_eq!(ht.snr[0], 1.280172047646851752e+03);
    assert_eq!(ht.spectral_max[0], 1.900684102619292446e+02);
    assert_eq!(ht.freq_detection[0], 8771520.742720725015);
    assert_eq!(ht.doppler_noise[0], 1.0239425933587121e-02);
    close(ht.sky_frequency(0), 8_420_771_520.742_72, 2e-6, "Ht sky frequency");
    // 1-s detections, time-tagged at the middle of each second
    assert!(ht.time.windows(2).all(|w| w[1].since(w[0]) == 1.0));

    let ur = Fdets::parse(&text("Fdets.mex2013.12.28.Ur.complete.r2i.txt")).unwrap();
    assert_eq!(format!("{}", ur.time[0]), "2013-12-28T19:17:05.500 UTC");
    assert_eq!(ur.freq_detection[0], 8832916.104990063235);
    assert_eq!(ur.doppler_noise[1], -1.8380991180494854e-02);
}

/// PRIDE detections against the DSN's own Doppler of the same signal, with no model in between.
/// During the fly-by Hartebeesthoek (three-way) and DSS-63 (two-way, ODF) received the same downlink
/// of the same DSS-63 uplink. The difference of the two sky frequencies is the slowly varying
/// difference of the two stations' topocentric Doppler (about -6.1 kHz) plus the noise that is not
/// common; whatever the spacecraft and the uplink do cancels, but only if the two series are aligned
/// in time. Checks at once the reconstruction `base + detection`, the mid-window time tag of the
/// Fdets file, and the time-tag and sky-frequency conventions of the ODF reader.
#[test]
fn flyby_detections_agree_with_dsn_doppler() {
    let fd = Fdets::parse(&text(FLYBY)).unwrap();
    let utc = |text: &str| Epoch::<Utc>::parse(text).unwrap();
    assert_eq!((fd.len(), fd.time[0], fd.time[657]), (658, utc("2013-12-29T07:04:00.5"), utc("2013-12-29T07:24:56.5")));
    let odf = Odf::parse(&data("m00odf0l1a_odf_133630350_00.trimmed.dat")).unwrap();
    let d = &odf.doppler;
    let dsn = |t: Epoch<Utc>| {
        (0..d.len()).find(|&i| d.data_type[i] == TWO_WAY && d.time[i] == t).map(|i| d.sky_frequency(i).unwrap())
    };
    // (min, max, RMS second difference) of f_Ht(t) - f_DSS63(t + shift) over detections `rows`
    let roughness = |rows: std::ops::Range<usize>, shift: f64| {
        let diff: Vec<f64> = rows.map(|i| fd.sky_frequency(i) - dsn(fd.time[i].shift(shift)).unwrap()).collect();
        let second: Vec<f64> = diff.windows(3).map(|w| w[2] - 2.0 * w[1] + w[0]).collect();
        let (lo, hi) = diff.iter().fold((f64::MAX, f64::MIN), |m, x| (m.0.min(*x), m.1.max(*x)));
        (lo, hi, (second.iter().map(|x| x * x).sum::<f64>() / second.len() as f64).sqrt())
    };

    // 1. Ten minutes around the closest approach: Doppler rate 19 Hz/s but hardly any curvature.
    let (minus, same, plus) = (roughness(0..601, -1.0), roughness(0..601, 0.0), roughness(0..601, 1.0));
    println!(
        "Ht - DSS-63, 07:04-07:14 (min Hz, max Hz, RMS 2nd difference Hz): -1 s {minus:?} | 0 s {same:?} | +1 s {plus:?}"
    );
    // Hartebeesthoek recedes from the spacecraft ~218 m/s faster than Madrid: -6.1 kHz at 8.42 GHz,
    // drifting by 48 Hz in ten minutes, and smooth to 10 mHz (the 1-s noise of the two receivers).
    assert!(-6130.0 < same.0 && same.1 < -6070.0 && same.2 < 0.011, "{same:?}");
    // A wrong pairing would move the difference by the Doppler rate (17 Hz per second of offset) but
    // roughens it by only 7-10 % here (loss of common-noise cancellation): a weak test of alignment.
    assert!(same.2 < minus.2 && same.2 < plus.2);
    close(minus.0 - same.0, 17.07, 0.01, "shift of the difference per second of misalignment [Hz]");

    // 2. The last minute before the downlink is lost: the transponder is losing the uplink and the
    // Doppler rate falls from 26.3 to 23.9 Hz/s in 20 s - seen identically at both stations. Aligned,
    // the difference stays smooth; one second off, the transient does not cancel.
    let (minus, same, plus) = (roughness(601..658, -1.0), roughness(601..658, 0.0), roughness(601..658, 1.0));
    println!(
        "Ht - DSS-63, 07:24:00-07:24:56: RMS 2nd difference {:.4} Hz aligned, {:.4} / {:.4} Hz at -1 / +1 s",
        same.2, minus.2, plus.2
    );
    assert!(same.2 < 0.03, "{same:?}");
    assert!(minus.2 > 4.0 * same.2 && plus.2 > 4.0 * same.2, "{minus:?} {same:?} {plus:?}");
}

/// The older two-column time tag and the extended header. Synthetic text: no real sample of this
/// layout was available, so this checks the parser against the format description only.
#[test]
fn mjd_seconds_layout() {
    let text = "# Observation conducted on 2020.02.22 at Cd rev. 0\n\
                # Base frequency: 8412.00 MHz dF: 0.2 Hz dT: 10 s Nscans: 1\n\
                # Format: Modified JD | Time(UTC) [s] | Signal-to-Noise | Spectral max | Freq detection [Hz] | Doppler noise [Hz] |\n\
                #\n\
                58901 3605.000 1.5e+03 2.0e+02 8771520.5 -1.0e-02\n";
    let fd = Fdets::parse(text).unwrap();
    assert_eq!((fd.station.as_str(), fd.base_freq, fd.integration), ("Cd", 8412.0e6, Some(10.0)));
    assert_eq!((fd.time[0].day(), fd.time[0].sec()), (58901, 3605.0));
    assert_eq!((fd.snr[0], fd.freq_detection[0], fd.doppler_noise[0]), (1500.0, 8771520.5, -0.01));
}

#[test]
fn malformed() {
    let good = text("Fdets.mex2013.12.28.Ht.complete.r2i.txt");
    assert!(Fdets::parse(&good.replace("Base frequency", "Bass frequency")).is_err()); // no base frequency
    assert!(Fdets::parse(&good.replace("8412.00 MHz", "8412.00 GHz")).is_err());
    assert!(Fdets::parse(&good.replace("2013-12-28T22:57:02.500", "2013-12-28T22:61:02.500")).is_err());
    assert!(Fdets::parse(&good.replace("1.280172047646851752e+03", "nan")).is_err());
    let header_only: String = good.lines().take(4).map(|l| format!("{l}\n")).collect();
    assert!(Fdets::parse(&header_only).is_err());
}
