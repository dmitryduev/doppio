//! A FITS image of the sky: two axes, 32-bit floats, a tangent-plane (`SIN`) world coordinate
//! system about a reference position, and the restoring beam. What `doppio image -o` writes and
//! any FITS viewer shows.
//!
//! Pixels are stored as FITS orders them, the first row at the bottom: with a negative step along
//! the first axis, east is to the left and north is up.

use std::io::Read;

use doppio_core::{Error, Result};

use crate::idi::{BLOCK, Header, put_header};

fn bad(detail: impl Into<String>) -> Error {
    Error::parse("FITS image", detail)
}

/// An image with its coordinates.
#[derive(Clone, Debug, PartialEq)]
pub struct FitsImage {
    /// Pixels along the first axis (right ascension) and the second (declination).
    pub nx: usize,
    pub ny: usize,
    /// Row-major `ny x nx`.
    pub data: Vec<f32>,
    /// The reference position [rad] and the pixel it is at, counted from 1.
    pub ra: f64,
    pub dec: f64,
    pub crpix: [f64; 2],
    /// Equinox of the reference position [yr], as the data state it: 2000 is written as `FK5`,
    /// a year before 1984 as `FK4`. `None`: the data do not say, and neither `RADESYS` nor
    /// `EQUINOX` is written. Coordinates are never converted.
    pub equinox: Option<f64>,
    /// Pixel steps [rad]: the first is negative when east is to the left.
    pub cdelt: [f64; 2],
    /// `BUNIT`, `OBJECT`.
    pub unit: String,
    pub object: String,
    /// Restoring beam: full widths at half maximum [rad] and the position angle of the major axis
    /// [rad], from north through east.
    pub beam: Option<(f64, f64, f64)>,
    /// `HISTORY` lines, 72 characters each at most.
    pub history: Vec<String>,
}

impl FitsImage {
    /// The bytes of the file. `origin` goes into `ORIGIN` (the program and its version).
    pub fn write(&self, origin: &str) -> Vec<u8> {
        let num = |x: f64| format!("{x:.15E}");
        let text = |s: &str| format!("'{:<8}'", s.replace('\'', "''"));
        let mut cards: Vec<(String, String)> = vec![
            ("SIMPLE".into(), "T".into()),
            ("BITPIX".into(), "-32".into()),
            ("NAXIS".into(), "2".into()),
            ("NAXIS1".into(), self.nx.to_string()),
            ("NAXIS2".into(), self.ny.to_string()),
            ("BUNIT".into(), text(&self.unit)),
            ("OBJECT".into(), text(&self.object)),
            ("ORIGIN".into(), text(origin)),
        ];
        if let Some(year) = self.equinox {
            cards.push(("RADESYS".into(), text(if year < 1984.0 { "FK4" } else { "FK5" })));
            cards.push(("EQUINOX".into(), num(year)));
        }
        let axes = [("RA---SIN", self.ra), ("DEC--SIN", self.dec)];
        for (i, (kind, value)) in axes.iter().enumerate() {
            cards.push((format!("CTYPE{}", i + 1), text(kind)));
            cards.push((format!("CRVAL{}", i + 1), num(value.to_degrees())));
            cards.push((format!("CDELT{}", i + 1), num(self.cdelt[i].to_degrees())));
            cards.push((format!("CRPIX{}", i + 1), num(self.crpix[i])));
            cards.push((format!("CUNIT{}", i + 1), text("deg")));
        }
        if let Some((major, minor, pa)) = self.beam {
            cards.push(("BMAJ".into(), num(major.to_degrees())));
            cards.push(("BMIN".into(), num(minor.to_degrees())));
            cards.push(("BPA".into(), num(pa.to_degrees())));
        }
        cards.extend(self.history.iter().map(|line| ("HISTORY".to_string(), line.clone())));
        let mut out = Vec::new();
        put_header(&mut out, &cards);
        out.extend(self.data.iter().flat_map(|x| x.to_be_bytes()));
        out.resize(out.len().div_ceil(BLOCK) * BLOCK, 0);
        out
    }

    /// Read an image of two axes (further axes of one element are accepted) of 32- or 64-bit floats.
    pub fn read(r: &mut impl Read) -> Result<FitsImage> {
        let h = Header::read(r)?.ok_or_else(|| bad("the file is empty"))?;
        if h.get("SIMPLE") != Some("T") || h.get("GROUPS") == Some("T") {
            return Err(bad("not a FITS image"));
        }
        let axes = h.count("NAXIS")?;
        let bits = h.float("BITPIX")?;
        if axes < 2 || !(bits == -32.0 || bits == -64.0) {
            return Err(bad(format!("NAXIS = {axes}, BITPIX = {bits}: two axes of floats are read")));
        }
        let (nx, ny) = (h.count("NAXIS1")?, h.count("NAXIS2")?);
        for i in 3..=axes {
            if h.count(&format!("NAXIS{i}"))? != 1 {
                return Err(bad(format!("axis {i} has more than one element")));
            }
        }
        let width = (-bits / 8.0) as usize;
        let bytes = nx.checked_mul(ny).and_then(|n| n.checked_mul(width)).filter(|n| *n <= 1 << 32);
        let mut raw = vec![0u8; bytes.ok_or_else(|| bad(format!("{nx} x {ny} pixels are too many to hold")))?];
        r.read_exact(&mut raw).map_err(|_| bad("the file ends inside the image"))?;
        let scale = h.float("BSCALE").unwrap_or(1.0) as f32;
        let zero = h.float("BZERO").unwrap_or(0.0) as f32;
        let data = raw
            .chunks_exact(width)
            .map(|b| match width {
                4 => f32::from_be_bytes(b.try_into().unwrap()),
                _ => f64::from_be_bytes(b.try_into().unwrap()) as f32,
            })
            .map(|x| scale * x + zero)
            .collect();
        let degrees = |key: &str| h.float(key).map(f64::to_radians);
        let beam = match (degrees("BMAJ"), degrees("BMIN"), degrees("BPA")) {
            (Ok(major), Ok(minor), Ok(pa)) => Some((major, minor, pa)),
            _ => None,
        };
        Ok(FitsImage {
            nx,
            ny,
            data,
            ra: degrees("CRVAL1")?,
            dec: degrees("CRVAL2")?,
            crpix: [h.float("CRPIX1")?, h.float("CRPIX2")?],
            equinox: h.float("EQUINOX").or_else(|_| h.float("EPOCH")).ok(),
            cdelt: [degrees("CDELT1")?, degrees("CDELT2")?],
            unit: h.get("BUNIT").unwrap_or("").to_string(),
            object: h.get("OBJECT").unwrap_or("").to_string(),
            beam,
            // HISTORY cards carry no `=`: the header reader leaves them out
            history: Vec::new(),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sample() -> FitsImage {
        let mas = std::f64::consts::PI / 180.0 / 3600e3;
        FitsImage {
            nx: 5,
            ny: 3,
            data: (0..15).map(|i| i as f32 * 0.25 - 1.0).collect(),
            ra: 2.25,
            dec: -0.375,
            crpix: [3.0, 2.0],
            equinox: Some(2000.0),
            cdelt: [-0.1 * mas, 0.1 * mas],
            unit: "JY/BEAM".into(),
            object: "0000+000".into(),
            beam: Some((1.2 * mas, 0.5 * mas, (-12.0f64).to_radians())),
            history: vec!["made by a test".into(), "x".repeat(100)],
        }
    }

    #[test]
    fn reads_back_what_it_wrote() {
        let image = sample();
        let bytes = image.write("doppio test");
        assert_eq!(bytes.len(), 2 * BLOCK);
        let text = String::from_utf8_lossy(&bytes[..BLOCK]).to_string();
        for card in [
            "CTYPE1  = 'RA---SIN'",
            "CTYPE2  = 'DEC--SIN'",
            "BUNIT   = 'JY/BEAM '",
            "HISTORY made by a test",
            "ORIGIN  = 'doppio test'",
            "RADESYS = 'FK5     '",
            "EQUINOX =",
        ] {
            assert!(text.contains(card), "{card}");
        }
        // every card is 80 characters: the long history line was cut
        assert_eq!(text.find("END").unwrap() % 80, 0);
        let read = FitsImage::read(&mut &bytes[..]).unwrap();
        let close = |a: f64, b: f64| (a - b).abs() <= 1e-15 * b.abs();
        assert!(close(read.ra, image.ra) && close(read.dec, image.dec));
        assert!(close(read.cdelt[0], image.cdelt[0]) && close(read.cdelt[1], image.cdelt[1]));
        let (a, b) = (read.beam.unwrap(), image.beam.unwrap());
        assert!(close(a.0, b.0) && close(a.1, b.1) && close(a.2, b.2));
        let rest = FitsImage {
            ra: image.ra,
            dec: image.dec,
            cdelt: image.cdelt,
            beam: image.beam,
            history: image.history.clone(),
            ..read
        };
        assert_eq!(rest, image);

        // the frame is the one the data state, or none
        let old = FitsImage { equinox: Some(1950.0), ..sample() }.write("doppio test");
        let text = String::from_utf8_lossy(&old[..BLOCK]).to_string();
        assert!(text.contains("RADESYS = 'FK4     '") && text.contains("EQUINOX =  1.950000000000000E3"), "{text}");
        assert_eq!(FitsImage::read(&mut &old[..]).unwrap().equinox, Some(1950.0));
        let unstated = FitsImage { equinox: None, ..sample() }.write("doppio test");
        let text = String::from_utf8_lossy(&unstated[..BLOCK]).to_string();
        assert!(!text.contains("RADESYS") && !text.contains("EQUINOX") && !text.contains("ICRS"));
        assert_eq!(FitsImage::read(&mut &unstated[..]).unwrap().equinox, None);
    }

    #[test]
    fn refuses_what_is_not_an_image() {
        let image = sample();
        let bytes = image.write("doppio test");
        let message = |bytes: &[u8]| FitsImage::read(&mut &bytes[..]).unwrap_err().to_string();
        assert!(message(&bytes[..BLOCK + 10]).contains("ends inside"));
        assert!(message(b"").contains("empty"));
        let mut table = Vec::new();
        put_header(
            &mut table,
            &[("SIMPLE".to_string(), "T".to_string()), ("BITPIX".into(), "8".into()), ("NAXIS".into(), "0".into())],
        );
        assert!(message(&table).contains("two axes"));
    }
}
