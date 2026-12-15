//! TU Wien gridded VMF3 (and V3GR) evaluated at a station: for stations the site-wise products lack.
//!
//! One file per epoch (00, 06, 12, 18 UT), one line per node of a global 1 x 1 degree grid, latitudes
//! 89.5 .. -89.5, east longitudes 0.5 .. 359.5; header lines start with `!`:
//!
//! ```text
//! ! Epoch:              2013 12 28 18 00  0.0
//! VMF3: lat lon ah aw zhd[m] zwd[m]
//! V3GR: the same, then Gn_h Ge_h Gn_w Ge_w [mm]
//! ```
//!
//! `zhd` and `zwd` refer to the height of the node, which `orography_ell_1x1` lists (one ellipsoidal
//! height [m] per node, in the order of the grid); `ah` refers to zero height. Source:
//! `https://vmf.geo.tuwien.ac.at/trop_products/GRID/1x1/{VMF3/VMF3_OP,V3GR/V3GR_OP}/` and
//! `/station_coord_files/orography_ell_1x1`, the VMF Data Server of TU Wien.
//!
//! The method is that of the server's product description and of its reference routines
//! `vmf3_grid.f90` and `grad_grid.f90` (Landskron & Boehm 2018, J. Geod. 92, 349 and 1387), with the
//! height reduction of Kouba (2008, J. Geod. 82, 193):
//!
//! * the four nodes around the station, each brought to the station height first: the hydrostatic
//!   zenith delay through the pressure (Saastamoinen backwards at the node height, the pressure
//!   times `(1 - 2.26e-5 dh)^5.225`, Saastamoinen forwards at the station height), the wet one as
//!   `zwd exp(-dh / 2000 m)`;
//! * bilinear interpolation of these, of `ah`, `aw` and of the gradients;
//! * in time as the site product: the epochs become the records of a [`VmfSite`], so the linear
//!   interpolation, its slope and the rule on gaps are [`VmfSite::sample`].
//!
//! `ah` stays at zero height: [`crate::troposphere()`] adds the height correction of Niell (1996) to
//! the hydrostatic mapping function, as it does for GPT3. The grid carries no surface meteorology.

// ponytail: `ah` and `aw` are interpolated and mapped once, with `b` and `c` at the station;
// `vmf3_grid.f90` maps at each node and interpolates the factors. At 5 deg elevation, for every
// station of TU Wien's VLBI list on 2013-12-28/29, the two differ by 4e-7 of the hydrostatic factor
// and 2e-4 of the wet one at most (0.01 and 0.5 mm of slant delay). Upgrade = keep the four `ah`,
// `aw` and map per node.

use doppio_core::{Epoch, Error, Result, Utc};

use crate::Geodetic;
use crate::vmf_site::{VmfKind, VmfSample, VmfSite};
use crate::zenith::saastamoinen_zhd;

const WHAT: &str = "VMF3 grid file";
/// Parallels of the 1 x 1 degree grid, and nodes on each.
const ROWS: usize = 180;
const COLUMNS: usize = 360;
/// The name of the only station of the records inside a [`GridSite`].
const NODE: &str = "GRID";

/// Ellipsoidal heights [m] of the nodes of the 1 x 1 degree grid, in its order (`orography_ell_1x1`).
pub fn parse_orography(text: &str) -> Result<Vec<f64>> {
    let what = "VMF3 grid orography";
    let heights: Vec<f64> = text
        .split_whitespace()
        .map(str::parse)
        .collect::<std::result::Result<_, _>>()
        .map_err(|_| Error::parse(what, "not a number"))?;
    if heights.len() != ROWS * COLUMNS {
        return Err(Error::parse(
            what,
            format!("{} heights; the 1 x 1 degree grid has {}", heights.len(), ROWS * COLUMNS),
        ));
    }
    if heights.iter().any(|h| !h.is_finite()) {
        return Err(Error::parse(what, "non-finite grid height"));
    }
    Ok(heights)
}

/// One of the four nodes around a station: its coordinates [deg], its place in the grid and its
/// weight in the bilinear interpolation.
struct Node {
    lat: f64,
    lon: f64,
    index: usize,
    weight: f64,
}

fn nodes(site: &Geodetic) -> [Node; 4] {
    // fractional row (from 89.5 deg north, southwards) and column (from 0.5 deg east) of the station
    let (y, x) = (89.5 - site.lat.to_degrees(), site.lon.to_degrees().rem_euclid(360.0) - 0.5);
    let (i, j) = (y.floor(), x.floor());
    let (wy, wx) = (y - i, x - j);
    [
        (i, j, (1.0 - wy) * (1.0 - wx)),
        (i, j + 1.0, (1.0 - wy) * wx),
        (i + 1.0, j, wy * (1.0 - wx)),
        (i + 1.0, j + 1.0, wy * wx),
    ]
    .map(|(i, j, weight)| {
        // polewards of the last parallel there is no second row: that parallel stands for the cap.
        // Columns wrap around at the Greenwich meridian.
        let (row, column) = (i.clamp(0.0, (ROWS - 1) as f64) as usize, j.rem_euclid(COLUMNS as f64) as usize);
        Node { lat: 89.5 - row as f64, lon: 0.5 + column as f64, index: row * COLUMNS + column, weight }
    })
}

/// The gridded product at one station: a record per epoch, reduced to the station height. `ah`
/// refers to zero height, and there is no meteorology (NaN): this is not a site product, and only
/// [`crate::troposphere()`] should read it.
#[derive(Clone, Debug)]
pub struct GridSite(VmfSite);

impl GridSite {
    /// `epochs`: the texts of the grid files that cover the time of interest, in any order (one at a
    /// time: a file is 3 to 5 MB); `orography` from [`parse_orography`].
    pub fn new(
        site: &Geodetic,
        orography: &[f64],
        epochs: impl IntoIterator<Item = Result<String>>,
    ) -> Result<GridSite> {
        if orography.len() != ROWS * COLUMNS {
            return Err(Error::parse("VMF3 grid orography", format!("{} heights", orography.len())));
        }
        if !site.lat.is_finite()
            || !site.lon.is_finite()
            || !site.height.is_finite()
            || site.lat.abs() > std::f64::consts::FRAC_PI_2
        {
            return Err(Error::out_of_range(
                "VMF3 station",
                "expected finite coordinates and latitude within ±90 degrees",
            ));
        }
        let nodes = nodes(site);
        let (mut rows, mut gradients) = (Vec::new(), None);
        for text in epochs {
            let (row, has_gradients) = record(&text?, &nodes, orography, site)?;
            if *gradients.get_or_insert(has_gradients) != has_gradients {
                return Err(Error::parse(WHAT, "epochs with and without gradients mixed"));
            }
            rows.push((NODE.to_string(), row));
        }
        if rows.is_empty() {
            return Err(Error::Missing("an epoch of the VMF3 grid".into()));
        }
        Ok(GridSite(VmfSite::from_rows(VmfKind::Vmf3, gradients == Some(true), rows)))
    }

    /// Whether the files carried north/east gradients (V3GR).
    pub fn has_gradients(&self) -> bool {
        self.0.has_gradients()
    }

    /// The records at `mjd` (UTC), as [`VmfSite::sample`]: [`Error::OutOfRange`] outside the epochs
    /// or inside a gap longer than 6 h.
    pub fn sample(&self, mjd: f64) -> Result<VmfSample> {
        self.0.sample(NODE, mjd)
    }
}

/// One epoch at the station, as a record of [`VmfSite::from_rows`], and whether the file has gradients.
fn record(text: &str, nodes: &[Node; 4], orography: &[f64], site: &Geodetic) -> Result<([f64; 12], bool)> {
    let bad = |why: String| Error::parse(WHAT, why);
    let (mut mjd, mut found) = (None, [const { None }; 4]);
    for line in text.lines() {
        if let Some(header) = line.strip_prefix('!') {
            if let Some(epoch) = header.trim_start().strip_prefix("Epoch:") {
                let [y, m, d, h, min, s] = epoch.split_whitespace().collect::<Vec<_>>()[..] else {
                    return Err(bad(format!("header `{line}`: not year month day hour minute second")));
                };
                let utc = Epoch::<Utc>::parse(&format!("{y}-{m}-{d}T{h}:{min}:{s}"))
                    .map_err(|_| bad(format!("invalid epoch in `{line}`")))?;
                if ![0.0, 21600.0, 43200.0, 64800.0].contains(&utc.sec()) || mjd.replace(utc.mjd()).is_some() {
                    return Err(bad("expected one epoch at 00, 06, 12 or 18 UT".into()));
                }
            }
            continue;
        }
        // 64800 lines, four of interest: only the latitude of the others is read
        let mut cols = line.split_whitespace();
        let Some(Ok(lat)) = cols.next().map(str::parse::<f64>) else { continue };
        if !nodes.iter().any(|n| (n.lat - lat).abs() < 1e-6) {
            continue;
        }
        let values: Vec<f64> =
            cols.map(str::parse).collect::<std::result::Result<_, _>>().map_err(|_| bad("not a number".into()))?;
        for (node, slot) in nodes.iter().zip(&mut found) {
            if (node.lat - lat).abs() < 1e-6 && values.first().is_some_and(|lon| (node.lon - lon).abs() < 1e-6) {
                *slot = Some(values[1..].to_vec());
            }
        }
    }
    let mjd = mjd.ok_or_else(|| bad("no `! Epoch:` line".into()))?;
    let mut row = [0.0; 12];
    (row[0], row[5], row[6], row[7]) = (mjd, f64::NAN, f64::NAN, f64::NAN);
    let mut gradients = None;
    for (node, values) in nodes.iter().zip(found) {
        let at = format!("the node at {} deg north, {} deg east (MJD {mjd:.2})", node.lat, node.lon);
        let v = values.ok_or_else(|| bad(format!("{at} is not in the file")))?;
        if !orography[node.index].is_finite() || v.iter().any(|value| !value.is_finite()) {
            return Err(bad(format!("{at} has a non-finite height or value")));
        }
        let has_gradients = match v.len() {
            4 => false,
            8 => true,
            n => return Err(bad(format!("{at} has {n} values, not 4 (VMF3) or 8 (V3GR)"))),
        };
        if *gradients.get_or_insert(has_gradients) != has_gradients {
            return Err(bad("nodes with and without gradients mixed".into()));
        }
        // Kouba (2008): the pressure that makes the node's zhd, taken to the station height, makes the
        // station's (saastamoinen_zhd is linear in the pressure; like vmf3_grid.f90, at the station's
        // latitude on both sides). The wet delay decays with a scale height of 2 km.
        let (h_node, h) = (orography[node.index], site.height);
        let pressure = (1.0 - 2.26e-5 * (h - h_node)).powf(5.225);
        let zhd = v[2] * pressure * saastamoinen_zhd(1.0, site.lat, h) / saastamoinen_zhd(1.0, site.lat, h_node);
        let zwd = v[3] * (-(h - h_node) / 2000.0).exp();
        for (k, x) in [v[0], v[1], zhd, zwd].into_iter().enumerate() {
            row[1 + k] += node.weight * x;
        }
        for (k, g) in v[4..].iter().enumerate() {
            row[8 + k] += node.weight * g * 1e-3; // mm -> m
        }
    }
    // Slots 5..8 are deliberately NaN because these files carry no surface weather.
    if row[1..5].iter().chain(&row[8..]).any(|x| !x.is_finite()) {
        return Err(bad(format!("non-finite interpolation at MJD {mjd:.2}; check grid values and station height")));
    }
    Ok((row, gradients == Some(true)))
}
