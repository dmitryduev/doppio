//! The visibility set: what a reader hands to imaging, one entry per visibility (a baseline at a
//! time in a band), as parallel arrays.

use doppio_core::{Error, Result};

use crate::Complex;

/// Calibrated visibilities of one source.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct VisSet {
    /// Baseline projection [wavelengths], counted so that a source `(l, m)` from the phase centre
    /// has the phase `-2 pi (u l + v m)`: the negative of the `UU`, `VV`, `WW` of a UVFITS or
    /// FITS-IDI file.
    pub u: Vec<f64>,
    pub v: Vec<f64>,
    pub w: Vec<f64>,
    /// Complex visibility [Jy].
    pub vis: Vec<Complex<f64>>,
    /// Weight: `1 / sigma^2` of the real and of the imaginary part, up to a common factor.
    pub weight: Vec<f64>,
    /// Seconds since 0 h of [`VisSet::mjd0`].
    pub time: Vec<f64>,
    /// Antenna numbers of the file.
    pub baseline: Vec<(u16, u16)>,
    /// Index of the band (IF).
    pub band: Vec<u16>,
    /// Index of the scan, see [`VisSet::assign_scans`].
    pub scan: Vec<u32>,
    /// MJD of the day the times count from.
    pub mjd0: i32,
}

impl VisSet {
    pub fn len(&self) -> usize {
        self.vis.len()
    }

    pub fn is_empty(&self) -> bool {
        self.vis.is_empty()
    }

    /// Add one visibility; its scan is 0 until [`VisSet::assign_scans`].
    #[allow(clippy::too_many_arguments)]
    pub fn push(&mut self, uvw: [f64; 3], vis: Complex<f64>, weight: f64, time: f64, baseline: (u16, u16), band: u16) {
        self.u.push(uvw[0]);
        self.v.push(uvw[1]);
        self.w.push(uvw[2]);
        self.vis.push(vis);
        self.weight.push(weight);
        self.time.push(time);
        self.baseline.push(baseline);
        self.band.push(band);
        self.scan.push(0);
    }

    /// The set is usable: arrays of one length, something in it, finite numbers, positive weights.
    pub fn check(&self) -> Result<()> {
        let n = self.len();
        let lengths = [
            self.u.len(),
            self.v.len(),
            self.w.len(),
            self.weight.len(),
            self.time.len(),
            self.baseline.len(),
            self.band.len(),
            self.scan.len(),
        ];
        if lengths.iter().any(|l| *l != n) {
            return Err(Error::out_of_range("visibility set", "arrays of different lengths"));
        }
        if n == 0 {
            return Err(Error::Missing("visibilities: none left after selection and flagging".into()));
        }
        for i in 0..n {
            let finite = self.u[i].is_finite() && self.v[i].is_finite() && self.vis[i].re.is_finite();
            if !(finite && self.vis[i].im.is_finite() && self.weight[i] > 0.0 && self.weight[i].is_finite()) {
                return Err(Error::out_of_range(
                    "visibility set",
                    format!("visibility {i} is not finite or has no weight"),
                ));
            }
        }
        Ok(())
    }

    /// The longest projected baseline [wavelengths].
    pub fn uv_max(&self) -> f64 {
        self.u.iter().zip(&self.v).map(|(u, v)| u.hypot(*v)).fold(0.0, f64::max)
    }

    /// Number scans in time order: a new one starts where the data stop for more than `gap`
    /// seconds. `None`: three times the shortest step between two times of the set, and 5 s or more.
    /// Returns the number of scans.
    pub fn assign_scans(&mut self, gap: Option<f64>) -> usize {
        let mut order: Vec<usize> = (0..self.len()).collect();
        order.sort_by(|a, b| self.time[*a].total_cmp(&self.time[*b]));
        let gap = gap.unwrap_or_else(|| {
            let steps = order.windows(2).map(|p| self.time[p[1]] - self.time[p[0]]);
            // half a millisecond: the resolution of a UVFITS time
            let shortest = steps.filter(|d| *d > 5e-4).fold(f64::INFINITY, f64::min);
            if shortest.is_finite() { (3.0 * shortest).max(5.0) } else { 5.0 }
        });
        let (mut scan, mut last) = (0u32, f64::NAN);
        for i in order {
            if self.time[i] - last > gap {
                scan += 1;
            }
            last = self.time[i];
            self.scan[i] = scan;
        }
        if self.is_empty() { 0 } else { scan as usize + 1 }
    }

    /// Scans in the set (the largest index plus one).
    pub fn n_scans(&self) -> usize {
        self.scan.iter().max().map_or(0, |s| *s as usize + 1)
    }

    /// Add the visibility of a point source of `flux` [Jy] at `(l, m)` [rad] from the phase centre.
    pub fn add_point(&mut self, flux: f64, l: f64, m: f64) {
        for i in 0..self.len() {
            let phase = -std::f64::consts::TAU * (self.u[i] * l + self.v[i] * m);
            self.vis[i] += Complex::from_polar(flux, phase);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn scans_end_where_the_data_stop() {
        let mut set = VisSet::default();
        for t in [0.0, 2.0, 4.0, 4.0, 100.0, 102.0, 300.0] {
            set.push([1.0, 2.0, 0.0], Complex::new(1.0, 0.0), 1.0, t, (1, 2), 0);
        }
        assert_eq!(set.assign_scans(None), 3);
        assert_eq!(set.scan, [0, 0, 0, 0, 1, 1, 2]);
        assert_eq!(set.assign_scans(Some(150.0)), 2);
        assert_eq!(set.n_scans(), 2);
        assert_eq!(set.assign_scans(Some(1.0)), 6);
        set.check().unwrap();
        set.weight[3] = 0.0;
        assert!(set.check().is_err());
        assert!(VisSet::default().check().is_err());
    }
}
