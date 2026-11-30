//! GPT3: empirical pressure, temperature, humidity, VMF3 `a` coefficients and gradients on a 5 deg
//! grid with annual and semi-annual terms (Landskron & Boehm 2018, J. Geod. 92, 349).
//!
//! Port of `gpt3_5.f90` by D. Landskron (TU Wien, 2018). The grid file `gpt3_5.grd` (1.1 MB,
//! <https://vmf.geo.tuwien.ac.at/codes/gpt3_5.grd>, TU Wien) ships inside `doppio-data`, which
//! unpacks it into the data store, and [`Gpt3Grid::parse`] reads it. Differences from the
//! reference: SI outputs (Pa, K, K/m), and the bilinear stencil is found by flooring the cell
//! coordinate instead of "nearest node plus sign" (the same four nodes and weights).
//! Terms of the code and of the grid: `REFERENCES.md` at the root of the repository.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use doppio_core::{Error, Result};

use crate::Geodetic;
use crate::mapping::day_of_year;

const N_POD: usize = 36;
const N_LON: usize = 72;
const STEP: f64 = 5.0; // ponytail: 5 deg grid only; gpt3_1.grd (1 deg, 29 MB) needs N_POD/N_LON/STEP as fields

/// Mean, annual cos, annual sin, semi-annual cos, semi-annual sin.
type Seasonal = [f64; 5];

/// The parsed `gpt3_5.grd`: 36 x 72 nodes from (87.5 N, 2.5 E), latitude descending, longitude fastest.
#[derive(Clone, Debug)]
pub struct Gpt3Grid {
    pressure: Vec<Seasonal>,    // Pa
    temperature: Vec<Seasonal>, // K
    humidity: Vec<Seasonal>,    // specific humidity, kg/kg
    lapse: Vec<Seasonal>,       // K/m
    undulation: Vec<f64>,       // m
    orography: Vec<f64>,        // orthometric height of the node, m
    ah: Vec<Seasonal>,
    aw: Vec<Seasonal>,
    lambda: Vec<Seasonal>,
    tm: Vec<Seasonal>,   // K
    gn_h: Vec<Seasonal>, // m
    ge_h: Vec<Seasonal>,
    gn_w: Vec<Seasonal>,
    ge_w: Vec<Seasonal>,
}

/// GPT3 values at a site and epoch. All refer to the site height except `ah`, which refers to zero
/// height (use [`crate::mapping::mf_vmf3_ht`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Gpt3 {
    /// Total pressure [Pa].
    pub pressure: f64,
    /// Temperature [K].
    pub temperature: f64,
    /// Temperature lapse rate [K/m] (negative when temperature falls with height).
    pub lapse_rate: f64,
    /// Mean temperature weighted with the water vapour pressure [K].
    pub tm: f64,
    /// Water vapour pressure [Pa].
    pub wvp: f64,
    /// Hydrostatic VMF3 `a` coefficient.
    pub ah: f64,
    /// Wet VMF3 `a` coefficient.
    pub aw: f64,
    /// Water vapour decrease factor.
    pub lambda: f64,
    /// Geoid undulation [m].
    pub undulation: f64,
    /// Hydrostatic north and east gradients [m].
    pub gn_h: f64,
    pub ge_h: f64,
    /// Wet north and east gradients [m].
    pub gn_w: f64,
    pub ge_w: f64,
}

impl Gpt3Grid {
    /// Parse the text of `gpt3_5.grd`: one `%` comment line, then 2592 rows of 64 numbers
    /// (lat lon [deg], then p [Pa], T [K], Q [g/kg], dT [mK/m] (5 each), undulation and orography [m],
    /// 1000 ah, 1000 aw, lambda, Tm [K], and the four gradients [1e-5 m] (5 each)).
    pub fn parse(text: &str) -> Result<Self> {
        let n = N_POD * N_LON;
        let mut g = Gpt3Grid {
            pressure: Vec::with_capacity(n),
            temperature: Vec::with_capacity(n),
            humidity: Vec::with_capacity(n),
            lapse: Vec::with_capacity(n),
            undulation: Vec::with_capacity(n),
            orography: Vec::with_capacity(n),
            ah: Vec::with_capacity(n),
            aw: Vec::with_capacity(n),
            lambda: Vec::with_capacity(n),
            tm: Vec::with_capacity(n),
            gn_h: Vec::with_capacity(n),
            ge_h: Vec::with_capacity(n),
            gn_w: Vec::with_capacity(n),
            ge_w: Vec::with_capacity(n),
        };
        let bad = |line: usize, why: &str| Error::parse("GPT3 grid", format!("line {line}: {why}"));
        for (no, line) in
            text.lines().enumerate().filter(|(_, l)| !l.trim().is_empty() && !l.trim_start().starts_with('%'))
        {
            let row: Vec<f64> = line
                .split_whitespace()
                .map(str::parse)
                .collect::<std::result::Result<_, _>>()
                .map_err(|_| bad(no + 1, "not a number"))?;
            if row.len() != 64 {
                return Err(bad(no + 1, "expected 64 columns"));
            }
            let i = g.undulation.len();
            let (lat, lon) = (90.0 - STEP / 2.0 - STEP * (i / N_LON) as f64, STEP / 2.0 + STEP * (i % N_LON) as f64);
            // the file writes longitudes beyond 180 deg as negative
            if i >= n || (row[0] - lat).abs() > 1e-6 || (row[1].rem_euclid(360.0) - lon).abs() > 1e-6 {
                return Err(bad(no + 1, "not the 5 deg GPT3 node sequence"));
            }
            let five = |k: usize, scale: f64| -> Seasonal { std::array::from_fn(|j| row[k + j] * scale) };
            g.pressure.push(five(2, 1.0));
            g.temperature.push(five(7, 1.0));
            g.humidity.push(five(12, 1e-3));
            g.lapse.push(five(17, 1e-3));
            g.undulation.push(row[22]);
            g.orography.push(row[23]);
            g.ah.push(five(24, 1e-3));
            g.aw.push(five(29, 1e-3));
            g.lambda.push(five(34, 1.0));
            g.tm.push(five(39, 1.0));
            g.gn_h.push(five(44, 1e-5));
            g.ge_h.push(five(49, 1e-5));
            g.gn_w.push(five(54, 1e-5));
            g.ge_w.push(five(59, 1e-5));
        }
        if g.undulation.len() != n {
            return Err(Error::parse("GPT3 grid", format!("{} nodes, expected {n}", g.undulation.len())));
        }
        Ok(g)
    }

    /// GPT3 at `mjd` (UTC; only the day of year matters) for a site given by its ellipsoidal
    /// coordinates. Bilinear between the four surrounding nodes, each first reduced to the site
    /// height; nearest node within 2.5 deg of a pole.
    pub fn eval(&self, mjd: f64, site: &Geodetic) -> Gpt3 {
        let doy = day_of_year(mjd);
        let (s1, c1) = (doy / 365.25 * TAU).sin_cos();
        let (s2, c2) = (doy / 365.25 * 2.0 * TAU).sin_cos();
        let season = [1.0, c1, s1, c2, s2];
        let at = |v: &Seasonal| -> f64 { v.iter().zip(season).map(|(a, f)| a * f).sum() };

        let mut out = Gpt3 {
            pressure: 0.0,
            temperature: 0.0,
            lapse_rate: 0.0,
            tm: 0.0,
            wvp: 0.0,
            ah: 0.0,
            aw: 0.0,
            lambda: 0.0,
            undulation: 0.0,
            gn_h: 0.0,
            ge_h: 0.0,
            gn_w: 0.0,
            ge_w: 0.0,
        };
        for (ix, weight) in stencil(site.lat, site.lon) {
            if weight == 0.0 {
                continue;
            }
            const G_MEAN: f64 = 9.806_65; // m/s^2
            const M_DRY: f64 = 28.965e-3; // kg/mol
            const R_GAS: f64 = 8.3143; // J/(K mol)
            // height of the site above the node (orthometric)
            let dh = site.height - self.undulation[ix] - self.orography[ix];
            let (t0, p0, q) = (at(&self.temperature[ix]), at(&self.pressure[ix]), at(&self.humidity[ix]));
            let lapse = at(&self.lapse[ix]);
            let lambda = at(&self.lambda[ix]);
            // barometric reduction with the virtual temperature of the node
            let p = p0 * (-G_MEAN * M_DRY / (R_GAS * t0 * (1.0 + 0.6077 * q)) * dh).exp();
            // vapour pressure at the node, reduced with the decrease factor (Askne & Nordius 1987, eq. 14)
            let e = q * p0 / (0.622 + 0.378 * q) * (p / p0).powf(lambda + 1.0);
            out.pressure += weight * p;
            out.temperature += weight * (t0 + lapse * dh);
            out.lapse_rate += weight * lapse;
            out.tm += weight * at(&self.tm[ix]);
            out.wvp += weight * e;
            out.ah += weight * at(&self.ah[ix]);
            out.aw += weight * at(&self.aw[ix]);
            out.lambda += weight * lambda;
            out.undulation += weight * self.undulation[ix];
            out.gn_h += weight * at(&self.gn_h[ix]);
            out.ge_h += weight * at(&self.ge_h[ix]);
            out.gn_w += weight * at(&self.gn_w[ix]);
            out.ge_w += weight * at(&self.ge_w[ix]);
        }
        out
    }
}

/// The (node index, weight) pairs of the interpolation stencil at `lat`, `lon` [rad].
fn stencil(lat: f64, lon: f64) -> [(usize, f64); 4] {
    // degrees formed as in the reference (x * 180 / pi), so that points on a cell edge fall alike
    let pod = (FRAC_PI_2 - lat) * 180.0 / PI; // polar distance
    let lon = lon.rem_euclid(TAU) * 180.0 / PI;
    if pod <= STEP / 2.0 || pod >= 180.0 - STEP / 2.0 {
        let i = if pod <= STEP / 2.0 { 0 } else { N_POD - 1 };
        let j = ((lon / STEP).floor() as usize).min(N_LON - 1);
        return [(i * N_LON + j, 1.0), (0, 0.0), (0, 0.0), (0, 0.0)];
    }
    let x = (pod - STEP / 2.0) / STEP;
    let y = (lon - STEP / 2.0) / STEP;
    let (i0, fx) = (x.floor() as usize, x - x.floor());
    let fy = y - y.floor();
    let j0 = (y.floor() as i64).rem_euclid(N_LON as i64) as usize;
    let j1 = (j0 + 1) % N_LON;
    [
        (i0 * N_LON + j0, (1.0 - fx) * (1.0 - fy)),
        ((i0 + 1) * N_LON + j0, fx * (1.0 - fy)),
        (i0 * N_LON + j1, (1.0 - fx) * fy),
        ((i0 + 1) * N_LON + j1, fx * fy),
    ]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn stencil_weights() {
        // on a node: that node alone; weights always sum to one; longitude wraps across 0
        let s = stencil(47.5f64.to_radians(), 12.5f64.to_radians());
        let top = s.iter().copied().max_by(|a, b| a.1.total_cmp(&b.1)).unwrap();
        assert!((top.1 - 1.0).abs() < 1e-12 && top.0 == 8 * N_LON + 2, "{s:?}");
        let s = stencil(-33.3f64.to_radians(), 1.0f64.to_radians());
        assert!((s.iter().map(|x| x.1).sum::<f64>() - 1.0).abs() < 1e-15);
        assert_eq!((s[0].0 % N_LON, s[2].0 % N_LON), (71, 0));
        // polar caps: nearest node
        assert_eq!(stencil(89f64.to_radians(), 359.9f64.to_radians())[0], (71, 1.0));
        assert_eq!(stencil(-89f64.to_radians(), 0.0)[0], (35 * N_LON, 1.0));
    }

    #[test]
    fn rejects_garbage() {
        assert!(Gpt3Grid::parse("% header\n87.5 2.5 1 2 3\n").is_err());
        assert!(Gpt3Grid::parse("% header only\n").is_err());
    }
}
