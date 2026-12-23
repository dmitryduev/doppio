//! The visibility set: what a reader hands to imaging, one entry per visibility (a baseline at a
//! time in a band), as parallel arrays.

use doppio_core::{Error, Result};

use crate::Complex;

/// Calibrated visibilities of one source.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct VisSet {
    /// Baseline projection [wavelengths], counted so that a source `(l, m)` from the phase center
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

    /// The typical step between two integrations [s]: the median of the steps in time of one
    /// baseline in one band, over all of them. The times of different baselines are not compared:
    /// stamps a few milliseconds apart are one integration, not a step. `None` where no baseline
    /// has two times.
    pub fn typical_step(&self) -> Option<f64> {
        let mut order: Vec<usize> = (0..self.len()).collect();
        let key = |i: usize| (self.baseline[i], self.band[i]);
        order.sort_by(|a, b| key(*a).cmp(&key(*b)).then(self.time[*a].total_cmp(&self.time[*b])));
        let pairs = order.windows(2).filter(|p| key(p[0]) == key(p[1]));
        // half a millisecond: the resolution of a UVFITS time
        let mut steps: Vec<f64> = pairs.map(|p| self.time[p[1]] - self.time[p[0]]).filter(|d| *d > 5e-4).collect();
        steps.sort_by(f64::total_cmp);
        steps.get(steps.len() / 2).copied()
    }

    /// The gap [s] that ends a scan where none is given: three times the integration, and 5 s or
    /// more. The integration is the larger of what the file states (`integration` [s], 0 for
    /// nothing) and [`VisSet::typical_step`]: averaged data keep the integration time they were
    /// recorded with.
    pub fn scan_gap(&self, integration: f64) -> f64 {
        let step = self.typical_step().unwrap_or(0.0).max(if integration.is_finite() { integration } else { 0.0 });
        (3.0 * step).max(5.0)
    }

    /// Number scans in time order: a new one starts where the data stop for more than `gap`
    /// seconds. `None`: [`VisSet::scan_gap`] with no stated integration. Returns the number of scans.
    pub fn assign_scans(&mut self, gap: Option<f64>) -> usize {
        let mut order: Vec<usize> = (0..self.len()).collect();
        order.sort_by(|a, b| self.time[*a].total_cmp(&self.time[*b]));
        let gap = gap.unwrap_or_else(|| self.scan_gap(0.0));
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

    /// Add the visibility of a point source of `flux` [Jy] at `(l, m)` [rad] from the phase center.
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

    /// Time stamps of one baseline 5 ms off those of the others do not make every integration a
    /// scan: the step is counted along a baseline.
    #[test]
    fn scans_survive_time_stamps_that_differ_between_baselines() {
        let mut set = VisSet::default();
        for scan in 0..24 {
            for i in 0..4 {
                for (k, pair) in [(1, 2), (1, 3), (2, 3)].into_iter().enumerate() {
                    let late = if k == 2 { 0.005 } else { 0.0 };
                    let time = 600.0 * f64::from(scan) + 30.0 * f64::from(i) + late;
                    set.push([1.0, 2.0, 0.0], Complex::new(1.0, 0.0), 1.0, time, pair, 0);
                }
            }
        }
        assert!((set.typical_step().unwrap() - 30.0).abs() < 1e-9);
        assert_eq!((set.scan_gap(0.0), set.scan_gap(2.0), set.scan_gap(60.0)), (90.0, 90.0, 180.0));
        assert_eq!(set.assign_scans(None), 24);
        assert!(set.scan.iter().enumerate().all(|(i, s)| *s as usize == i / 12));
        // one time per baseline: no step to go by, 5 s
        let mut single = VisSet::default();
        single.push([1.0, 2.0, 0.0], Complex::new(1.0, 0.0), 1.0, 0.0, (1, 2), 0);
        assert_eq!((single.typical_step(), single.scan_gap(0.0)), (None, 5.0));
    }
}
