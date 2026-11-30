//! PRIDE frequency detections (`Fdets.<sc><yyyy.mm.dd>.<St>.*.r2i.txt`) written by SDtracker.
//!
//! Four `#` header lines, then one detection per line:
//!
//! ```text
//! # Observation conducted on 2013.12.28 at Ht rev. 2
//! # Base frequency: 8412.00 MHz
//! # Format: UTC Time | Signal-to-Noise | Spectral max | Freq detection [Hz] | Doppler noise [Hz] |
//! #
//! 2013-12-28T22:57:02.500 1.280172047646851752e+03 1.900684102619292446e+02  8771520.742720725015 +1.0239425933587121e-02
//! ```
//!
//! Older files carry the time as two columns, `MJD` and `UTC seconds of day`, and may append
//! `dF: <Hz> dT: <s>` to the base-frequency line.
//!
//! The observable is the topocentric carrier frequency referred to the station's H-maser,
//! `f_sky = base_freq + freq_detection`, time-tagged in station UTC at the middle of the integration
//! window (the GR035 files: `:xx.500` for 1-s windows). It still contains the maser's fractional
//! frequency offset (the `$CLOCK` rate of the VEX file).

use doppio_core::{Epoch, Error, Result, Utc};

use crate::text::{epoch_iso, float};

/// A frequency-detection file, struct-of-arrays in file order.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Fdets {
    /// Station code of the header (`"Ht"`).
    pub station: String,
    /// Observation date of the header as written (`"2013.12.28"`).
    pub date: String,
    /// Base (channel-edge) frequency [Hz] that detections are relative to.
    pub base_freq: f64,
    /// Integration time `dT` [s] if the header states it.
    pub integration: Option<f64>,
    /// Time tag: middle of the integration window, station UTC.
    pub time: Vec<Epoch<Utc>>,
    /// Signal-to-noise ratio of the detection.
    pub snr: Vec<f64>,
    /// Normalised spectral maximum.
    pub spectral_max: Vec<f64>,
    /// Detected carrier frequency relative to `base_freq` [Hz].
    pub freq_detection: Vec<f64>,
    /// Stochastic Doppler noise [Hz].
    pub doppler_noise: Vec<f64>,
}

impl Fdets {
    /// Parse the text of an Fdets file.
    pub fn parse(text: &str) -> Result<Fdets> {
        let what = "Fdets";
        let mut f = Fdets { base_freq: f64::NAN, ..Fdets::default() };
        for (n, line) in text.lines().enumerate().map(|(n, l)| (n + 1, l.trim())).filter(|(_, l)| !l.is_empty()) {
            let bad = |detail: String| Error::parse(what, format!("line {n}: {detail}"));
            if let Some(header) = line.strip_prefix('#') {
                let tokens: Vec<&str> = header.split_whitespace().collect();
                // "Observation conducted on <date> at <St> rev. <n>"
                if let [.., "on", date, "at", station, "rev.", _] = tokens[..] {
                    (f.date, f.station) = (date.to_string(), station.to_string());
                }
                // "Base frequency: <value> MHz [dF: <Hz> dT: <s> ...]"
                if let ["Base", "frequency:", value, unit, rest @ ..] = &tokens[..] {
                    if *unit != "MHz" {
                        return Err(bad(format!("base frequency unit {unit:?}, expected MHz")));
                    }
                    f.base_freq = float(value, what)? * 1e6;
                    if let Some(i) = rest.iter().position(|t| *t == "dT:") {
                        f.integration = Some(float(rest.get(i + 1).copied().unwrap_or(""), what)?);
                    }
                }
                continue;
            }
            let c: Vec<&str> = line.split_whitespace().collect();
            let (time, values) = match c.len() {
                5 => (epoch_iso(c[0], what)?, &c[1..]),
                // ponytail: the MJD + seconds layout is implemented from the format description only
                // (no real sample at hand); check against a pre-2013 file before relying on it
                6 => {
                    let (mjd, sec) = (float(c[0], what)?, float(c[1], what)?);
                    if mjd.fract() != 0.0 || !(0.0..200_000.0).contains(&mjd) || !(0.0..86_401.0).contains(&sec) {
                        return Err(bad(format!("bad time tag {} {}", c[0], c[1])));
                    }
                    (Epoch::new(mjd as i32, sec), &c[2..])
                }
                k => return Err(bad(format!("expected 5 or 6 columns, found {k}"))),
            };
            f.time.push(time);
            f.snr.push(float(values[0], what)?);
            f.spectral_max.push(float(values[1], what)?);
            f.freq_detection.push(float(values[2], what)?);
            f.doppler_noise.push(float(values[3], what)?);
        }
        if f.base_freq.is_nan() {
            return Err(Error::Missing("Fdets header line 'Base frequency: <value> MHz'".into()));
        }
        if f.time.is_empty() {
            return Err(Error::parse(what, "no detections"));
        }
        Ok(f)
    }

    pub fn len(&self) -> usize {
        self.time.len()
    }
    pub fn is_empty(&self) -> bool {
        self.time.is_empty()
    }

    /// Absolute topocentric sky frequency [Hz] of detection `i`: `base_freq + freq_detection[i]`.
    pub fn sky_frequency(&self, i: usize) -> f64 {
        self.base_freq + self.freq_detection[i]
    }
}
