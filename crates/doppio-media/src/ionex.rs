//! IONEX 1.0 / 1.1 global ionosphere maps (Schaer, Gurtner & Feltens 1998): parser and
//! interpolation of the vertical TEC in space and time.
//!
//! * Space: bilinear between the four surrounding grid nodes. Longitude is periodic; beyond the
//!   first / last latitude row (normally +-87.5 deg) the nearest row is used (polar cap).
//! * Time: the two maps bracketing the epoch are each evaluated at a longitude rotated with the Sun,
//!   `lon'_i = lon + (t - T_i) * 360 deg / day`, and blended linearly (the scheme recommended by the
//!   IONEX specification: the TEC pattern is far more stationary in a Sun-fixed frame).
//!   Epochs outside the maps are an error; no extrapolation.
//! * Grid nodes flagged `9999` (no value) make any interpolation that needs them an error.
//!
//! Latitudes are geocentric (the maps live on a spherical shell of radius `base_radius + height`).
//! Only the TEC maps are read; RMS and HEIGHT maps are skipped.

use std::f64::consts::TAU;

use doppio_core::constants::DAY;
use doppio_core::{Epoch, Error, Result, Utc};

use crate::{TECU, inflate_text};

/// Vertical TEC maps of one or more IONEX files.
#[derive(Clone, Debug)]
pub struct Ionex {
    /// Epochs of the maps (UT), ascending.
    pub epochs: Vec<Epoch<Utc>>,
    /// Latitude of the first grid row and the row spacing [rad] (IONEX order: 87.5 deg, -2.5 deg).
    pub lat0: f64,
    pub dlat: f64,
    pub nlat: usize,
    /// Longitude of the first grid column and the column spacing [rad] (usually -180 deg, 5 deg).
    pub lon0: f64,
    pub dlon: f64,
    pub nlon: usize,
    /// Mean Earth radius of the single-layer model [m] (`BASE RADIUS`).
    pub base_radius: f64,
    /// Height of the single layer above the base radius [m] (`HGT1`).
    pub height: f64,
    /// The `MAPPING FUNCTION` header field (`NONE`, `COSZ`, `QFAC`), for information.
    pub mapping_function: String,
    /// Seconds of each map since the first one (UT clock).
    secs: Vec<f64>,
    /// `[map][lat][lon]` vertical TEC [electrons/m^2]; NaN where the file has no value.
    tec: Vec<f64>,
}

fn bad(detail: impl Into<String>) -> Error {
    Error::parse("IONEX", detail)
}

/// Whitespace-separated numbers of the first 60 columns (the data part of a labelled record).
fn fields(line: &str) -> Result<Vec<f64>> {
    let data = line.get(..60).unwrap_or(line);
    data.split_whitespace()
        .map(|s| s.parse().map_err(|_| bad(format!("bad number in `{}`", line.trim_end()))))
        .collect()
}

/// The three numbers of a `(2X,3F6.1)` header record (HGT, LAT, LON grids); the fields may touch.
fn triple(line: &str) -> Result<[f64; 3]> {
    let num = |k: usize| line.get(2 + 6 * k..8 + 6 * k).and_then(|s| s.trim().parse::<f64>().ok());
    match (num(0), num(1), num(2)) {
        (Some(a), Some(b), Some(c)) => Ok([a, b, c]),
        _ => Err(bad(format!("bad grid definition `{}`", line.trim_end()))),
    }
}

fn label(line: &str) -> &str {
    line.get(60..).unwrap_or("").trim()
}

fn epoch(line: &str) -> Result<Epoch<Utc>> {
    let f = fields(line)?;
    if f.len() != 6 {
        return Err(bad(format!("bad epoch `{}`", line.trim_end())));
    }
    Ok(Epoch::from_ymd_hms(f[0] as i32, f[1] as u32, f[2] as u32, f[3] as u32, f[4] as u32, f[5]))
}

/// UT clock seconds from `a` to `b` (leap seconds deliberately ignored: the maps follow the Sun).
fn ut_seconds(a: Epoch<Utc>, b: Epoch<Utc>) -> f64 {
    (b.day() - a.day()) as f64 * DAY + (b.sec() - a.sec())
}

impl Ionex {
    /// Parse the text of an (uncompressed) IONEX file.
    pub fn parse(text: &str) -> Result<Ionex> {
        let mut lines = text.lines();

        // ---- header
        let (mut lat, mut lon, mut hgt) = (None, None, None);
        let (mut base_radius, mut exponent, mut dimension) = (None, -1i32, 2.0);
        let mut mapping_function = String::new();
        let mut version = None;
        loop {
            let line = lines.next().ok_or_else(|| bad("no END OF HEADER"))?;
            match label(line) {
                "IONEX VERSION / TYPE" => {
                    version = line.get(..20).and_then(|s| s.trim().parse::<f64>().ok());
                    if line.get(20..21) != Some("I") {
                        return Err(bad("not an ionosphere-map file"));
                    }
                }
                "MAPPING FUNCTION" => mapping_function = line.get(..60).unwrap_or(line).trim().to_string(),
                "BASE RADIUS" => base_radius = fields(line)?.first().copied(),
                "MAP DIMENSION" => dimension = *fields(line)?.first().ok_or_else(|| bad("empty MAP DIMENSION"))?,
                "HGT1 / HGT2 / DHGT" => hgt = Some(triple(line)?),
                "LAT1 / LAT2 / DLAT" => lat = Some(triple(line)?),
                "LON1 / LON2 / DLON" => lon = Some(triple(line)?),
                "EXPONENT" => exponent = *fields(line)?.first().ok_or_else(|| bad("empty EXPONENT"))? as i32,
                "END OF HEADER" => break,
                _ => {}
            }
        }
        match version {
            Some(v) if (1.0..2.0).contains(&v) => {}
            _ => return Err(bad("missing or unsupported IONEX VERSION (need 1.x)")),
        }
        let axis = |name: &str, v: Option<[f64; 3]>| -> Result<(f64, f64, usize)> {
            match v {
                Some([a, b, d]) if d != 0.0 && ((b - a) / d).round() >= 1.0 && ((b - a) / d).fract().abs() < 1e-6 => {
                    Ok((a.to_radians(), d.to_radians(), ((b - a) / d).round() as usize + 1))
                }
                _ => Err(bad(format!("missing or invalid {name} grid"))),
            }
        };
        let (lat0, dlat, nlat) = axis("LAT1 / LAT2 / DLAT", lat)?;
        let (lon0, dlon, nlon) = axis("LON1 / LON2 / DLON", lon)?;
        let height = match hgt {
            Some([h1, h2, _]) if dimension == 2.0 && h1 == h2 => h1 * 1e3,
            _ => return Err(bad("only two-dimensional (single-layer) maps are supported")),
        };
        let base_radius = base_radius.ok_or_else(|| bad("no BASE RADIUS"))? * 1e3;

        // ---- maps
        let per_line = 16;
        let data_lines = nlon.div_ceil(per_line);
        let mut epochs = Vec::new();
        let mut tec: Vec<f64> = Vec::new();
        while let Some(line) = lines.next() {
            match label(line) {
                "START OF TEC MAP" => {
                    let base = tec.len();
                    tec.resize(base + nlat * nlon, f64::NAN);
                    let mut rows_read = 0;
                    let mut t = None;
                    loop {
                        let line = lines.next().ok_or_else(|| bad("truncated TEC map"))?;
                        match label(line) {
                            "EPOCH OF CURRENT MAP" => t = Some(epoch(line)?),
                            "EXPONENT" => {
                                exponent = *fields(line)?.first().ok_or_else(|| bad("empty EXPONENT"))? as i32
                            }
                            "LAT/LON1/LON2/DLON/H" => {
                                // (2X,5F6.1): the fields may touch, so cut by column
                                let num = |k: usize| -> Result<f64> {
                                    line.get(2 + 6 * k..8 + 6 * k)
                                        .and_then(|s| s.trim().parse::<f64>().ok())
                                        .ok_or_else(|| bad(format!("bad record `{}`", line.trim_end())))
                                };
                                let row = ((num(0)?.to_radians() - lat0) / dlat).round();
                                let same = |a: f64, b: f64| (a.to_radians() - b).abs() < 1e-9;
                                if !(0.0..nlat as f64).contains(&row) || !same(num(1)?, lon0) || !same(num(3)?, dlon) {
                                    return Err(bad(format!(
                                        "latitude band off the header grid: `{}`",
                                        line.trim_end()
                                    )));
                                }
                                let mut k = base + row as usize * nlon;
                                let end = k + nlon;
                                let scale = 10f64.powi(exponent) * TECU;
                                for _ in 0..data_lines {
                                    let line = lines.next().ok_or_else(|| bad("truncated latitude band"))?;
                                    // I5 fields
                                    for i in 0..per_line.min(end - k) {
                                        let v: i32 = line
                                            .get(5 * i..5 * i + 5)
                                            .and_then(|s| s.trim().parse().ok())
                                            .ok_or_else(|| bad(format!("bad TEC values `{}`", line.trim_end())))?;
                                        tec[k] = if v == 9999 { f64::NAN } else { v as f64 * scale };
                                        k += 1;
                                    }
                                }
                                rows_read += 1;
                            }
                            "END OF TEC MAP" => break,
                            other => return Err(bad(format!("unexpected record `{other}` inside a TEC map"))),
                        }
                    }
                    if rows_read != nlat {
                        return Err(bad(format!("TEC map with {rows_read} latitude bands, expected {nlat}")));
                    }
                    epochs.push(t.ok_or_else(|| bad("TEC map without EPOCH OF CURRENT MAP"))?);
                }
                "START OF RMS MAP" | "START OF HEIGHT MAP" => {
                    // ponytail: RMS / HEIGHT maps skipped; keep the RMS maps once an error budget wants them
                    for line in lines.by_ref() {
                        if matches!(label(line), "END OF RMS MAP" | "END OF HEIGHT MAP") {
                            break;
                        }
                    }
                }
                "END OF FILE" => break,
                _ => {}
            }
        }
        if epochs.is_empty() {
            return Err(bad("no TEC maps"));
        }
        let secs: Vec<f64> = epochs.iter().map(|&e| ut_seconds(epochs[0], e)).collect();
        if !secs.is_sorted_by(|a, b| a < b) {
            return Err(bad("map epochs not ascending"));
        }
        Ok(Ionex { epochs, lat0, dlat, nlat, lon0, dlon, nlon, base_radius, height, mapping_function, secs, tec })
    }

    /// Parse an IONEX file as downloaded: `.Z` (compress), `.gz` or plain text.
    pub fn from_bytes(bytes: &[u8]) -> Result<Ionex> {
        Ionex::parse(&inflate_text(bytes)?)
    }

    /// Append the maps of a later file on the same grid (e.g. the next day). Maps of `later` at or
    /// before the last epoch already present are dropped (daily files repeat the 24 h map as 00 h).
    pub fn append(&mut self, later: &Ionex) -> Result<()> {
        let same = (self.nlat, self.nlon) == (later.nlat, later.nlon)
            && [self.lat0 - later.lat0, self.dlat - later.dlat, self.lon0 - later.lon0, self.dlon - later.dlon]
                .iter()
                .all(|d| d.abs() < 1e-9)
            && self.base_radius == later.base_radius
            && self.height == later.height;
        if !same {
            return Err(bad("cannot append IONEX maps on a different grid or shell"));
        }
        let last = *self.secs.last().unwrap();
        let n = self.nlat * self.nlon;
        for (i, &e) in later.epochs.iter().enumerate() {
            let s = ut_seconds(self.epochs[0], e);
            if s > last {
                self.epochs.push(e);
                self.secs.push(s);
                self.tec.extend_from_slice(&later.tec[i * n..(i + 1) * n]);
            }
        }
        Ok(())
    }

    /// Radius of the single-layer shell [m].
    pub fn shell_radius(&self) -> f64 {
        self.base_radius + self.height
    }

    /// Seconds of `utc` after the first map (UT clock).
    pub(crate) fn seconds(&self, utc: Epoch<Utc>) -> f64 {
        ut_seconds(self.epochs[0], utc)
    }

    /// Seconds of the last map after the first one.
    pub(crate) fn span(&self) -> f64 {
        *self.secs.last().unwrap()
    }

    /// Vertical TEC [electrons/m^2] of map `map` at geocentric latitude `lat` and east longitude
    /// `lon` [rad], bilinear. With `wrap` the longitude is periodic; without it (legacy emulation)
    /// it is clamped to the grid edges.
    pub(crate) fn map_vtec(&self, map: usize, lat: f64, lon: f64, wrap: bool) -> Result<f64> {
        // ponytail: beyond the last latitude row (a 2.5 deg polar cap) the nearest row is used;
        // upgrade = interpolate across the pole
        let y = ((lat - self.lat0) / self.dlat).clamp(0.0, (self.nlat - 1) as f64);
        let cols = (self.nlon - 1) as f64;
        let mut x = (lon - self.lon0) / self.dlon;
        let global = (self.dlon.abs() * cols - TAU).abs() < 1e-9;
        if wrap && global {
            x = x.rem_euclid(cols);
        } else if wrap && !(0.0..=cols).contains(&x) {
            return Err(Error::out_of_range(
                "IONEX",
                format!("longitude {:.2} deg outside a regional map", lon.to_degrees()),
            ));
        }
        let x = x.clamp(0.0, cols);
        let (j, i) = ((y.floor() as usize).min(self.nlat - 2), (x.floor() as usize).min(self.nlon - 2));
        let (fy, fx) = (y - j as f64, x - i as f64);
        let node = |j: usize, i: usize| self.tec[(map * self.nlat + j) * self.nlon + i];
        let mut sum = 0.0;
        for (w, v) in [
            ((1.0 - fx) * (1.0 - fy), node(j, i)),
            (fx * (1.0 - fy), node(j, i + 1)),
            ((1.0 - fx) * fy, node(j + 1, i)),
            (fx * fy, node(j + 1, i + 1)),
        ] {
            if w != 0.0 {
                if v.is_nan() {
                    return Err(Error::Missing(format!(
                        "IONEX TEC value near lat {:.1} lon {:.1} deg in the map of {}",
                        lat.to_degrees(),
                        lon.to_degrees(),
                        self.epochs[map]
                    )));
                }
                sum += w * v;
            }
        }
        Ok(sum)
    }

    /// Vertical TEC at `t` seconds after the first map: linear blend of the two bracketing maps,
    /// each evaluated at the Sun-fixed longitude when `rotate` is set.
    pub(crate) fn vtec_at(&self, lat: f64, lon: f64, t: f64, rotate: bool, wrap: bool) -> Result<f64> {
        if t.is_nan() || t < 0.0 || t > self.span() {
            return Err(Error::out_of_range(
                "IONEX",
                format!(
                    "epoch {t:.0} s after the first map; maps span {} .. {}",
                    self.epochs[0],
                    self.epochs[self.epochs.len() - 1]
                ),
            ));
        }
        if self.secs.len() == 1 {
            return self.map_vtec(0, lat, lon, wrap);
        }
        let i = (self.secs.partition_point(|&s| s <= t).max(1) - 1).min(self.secs.len() - 2);
        let (t0, t1) = (self.secs[i], self.secs[i + 1]);
        let omega = if rotate { TAU / DAY } else { 0.0 };
        let w = (t - t0) / (t1 - t0);
        let a = self.map_vtec(i, lat, lon + omega * (t - t0), wrap)?;
        if w == 0.0 {
            return Ok(a);
        }
        let b = self.map_vtec(i + 1, lat, lon + omega * (t - t1), wrap)?;
        Ok((1.0 - w) * a + w * b)
    }

    /// Vertical TEC [electrons/m^2] at geocentric latitude `lat`, east longitude `lon` [rad] and
    /// epoch `utc`, interpolated in space (bilinear) and time (Sun-fixed, see the module docs).
    pub fn vtec(&self, lat: f64, lon: f64, utc: Epoch<Utc>) -> Result<f64> {
        self.vtec_at(lat, lon, self.seconds(utc), true, true)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A 3 x 5 global grid (60 deg x 90 deg), two maps one hour apart, EXPONENT 0.
    fn tiny() -> String {
        let h = |data: &str, label: &str| format!("{data:<60}{label}\n");
        let mut s = String::new();
        s += &h("     1.0            IONOSPHERE MAPS     GPS", "IONEX VERSION / TYPE");
        s += &h("  COSZ", "MAPPING FUNCTION");
        s += &h("  6371.0", "BASE RADIUS");
        s += &h("     2", "MAP DIMENSION");
        s += &h("   450.0 450.0   0.0", "HGT1 / HGT2 / DHGT");
        s += &h("    60.0 -60.0 -60.0", "LAT1 / LAT2 / DLAT");
        s += &h("  -180.0 180.0  90.0", "LON1 / LON2 / DLON");
        s += &h("     0", "EXPONENT");
        s += &h("", "END OF HEADER");
        for (k, hour) in [(1, 0), (2, 1)] {
            s += &h(&format!("{k:6}"), "START OF TEC MAP");
            s += &h(&format!("  2020     1     1{hour:6}     0     0"), "EPOCH OF CURRENT MAP");
            for (lat, vals) in [(60.0, [10, 20, 30, 40, 10]), (0.0, [50, 60, 70, 80, 50]), (-60.0, [1, 2, 9999, 4, 1])]
            {
                s += &h(&format!("  {lat:6.1}-180.0 180.0  90.0 450.0"), "LAT/LON1/LON2/DLON/H");
                s += &vals.map(|v| format!("{:5}", v + 100 * (k - 1))).concat();
                s += "\n";
            }
            s += &h(&format!("{k:6}"), "END OF TEC MAP");
        }
        s += &h("     1", "START OF RMS MAP");
        s += "garbage that must be skipped\n";
        s += &h("     1", "END OF RMS MAP");
        s += &h("", "END OF FILE");
        s
    }

    #[test]
    fn parse_and_interpolate() {
        let x = Ionex::parse(&tiny()).unwrap();
        assert_eq!((x.nlat, x.nlon, x.epochs.len()), (3, 5, 2));
        assert_eq!((x.base_radius, x.height, x.mapping_function.as_str()), (6371e3, 450e3, "COSZ"));
        let deg = f64::to_radians;
        let t0 = x.epochs[0];
        // nodes are reproduced; values are in electrons/m^2
        assert_eq!(x.vtec(deg(60.0), deg(-90.0), t0).unwrap(), 20.0 * TECU);
        assert_eq!(x.vtec(0.0, deg(90.0), t0).unwrap(), 80.0 * TECU);
        // bilinear centre of a cell; longitude is periodic (270 deg == -90 deg, 180 == -180)
        let c = x.vtec(deg(30.0), deg(-135.0), t0).unwrap();
        assert!((c / TECU - (10.0 + 20.0 + 50.0 + 60.0) / 4.0).abs() < 1e-12);
        assert_eq!(x.vtec(0.0, deg(270.0), t0).unwrap(), x.vtec(0.0, deg(-90.0), t0).unwrap());
        assert!((x.vtec(0.0, deg(180.0), t0).unwrap() / TECU - 50.0).abs() < 1e-12);
        // polar cap: the nearest row
        assert_eq!(x.vtec(deg(80.0), 0.0, t0).unwrap(), 30.0 * TECU);
        // a missing node is an error, as is an epoch outside the maps
        assert!(matches!(x.vtec(deg(-50.0), deg(10.0), t0), Err(Error::Missing(_))));
        assert!(matches!(x.vtec(0.0, 0.0, Epoch::from_ymd(2020, 1, 1, 3601.0)), Err(Error::OutOfRange { .. })));
        assert!(matches!(x.vtec(0.0, 0.0, Epoch::from_ymd(2019, 12, 31, 86399.0)), Err(Error::OutOfRange { .. })));
    }

    #[test]
    fn sun_fixed_time_interpolation() {
        let x = Ionex::parse(&tiny()).unwrap();
        let deg = f64::to_radians;
        // half an hour after map 1: map 1 is read 7.5 deg further east, map 2 7.5 deg further west
        let t = Epoch::from_ymd(2020, 1, 1, 1800.0);
        let v = x.vtec(0.0, deg(-45.0), t).unwrap() / TECU;
        let m1 = 60.0 + 10.0 * (52.5 / 90.0); // row lat 0 between -90 (60) and 0 deg (70)
        let m2 = 100.0 + 60.0 + 10.0 * (37.5 / 90.0);
        assert!((v - 0.5 * (m1 + m2)).abs() < 1e-10, "{v}");
        // without the rotation both maps are read at the same longitude
        let u = x.vtec_at(0.0, deg(-45.0), 1800.0, false, true).unwrap() / TECU;
        assert!((u - (65.0 + 165.0) / 2.0).abs() < 1e-10);
    }

    #[test]
    fn append_next_file_and_reject_garbage() {
        let mut a = Ionex::parse(&tiny()).unwrap();
        let b = Ionex::parse(&tiny().replace("  2020     1     1     1", "  2020     1     1     2")).unwrap();
        a.append(&b).unwrap(); // b holds 00 h (duplicate, dropped) and 02 h
        assert_eq!(a.epochs.len(), 3);
        assert_eq!(a.span(), 7200.0);
        assert!(a.vtec(0.0, 0.0, Epoch::from_ymd(2020, 1, 1, 5400.0)).is_ok());
        assert!(Ionex::parse("not an ionex file").is_err());
        assert!(Ionex::parse(&tiny().replace("END OF TEC MAP", "END OF XXX MAP")).is_err());
        assert!(Ionex::parse(&tiny().replace("   450.0 450.0   0.0", "   350.0 450.0  50.0")).is_err());
    }
}
