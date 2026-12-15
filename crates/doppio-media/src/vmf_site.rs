//! TU Wien site-wise troposphere products for VLBI stations: VMF3 (`.vmf3_r`), VMF3 with gradients
//! (`.v3gr_r`) and, for reproducing legacy results, VMF1 (`.vmf1_r`).
//!
//! One record per station and epoch (00, 06, 12, 18 UT), station name in columns 1-8:
//!
//! ```text
//! vmf3_r: name mjd ah aw zhd[m] zwd[m] p[hPa] T[degC] e[hPa]
//! v3gr_r: the same, then Gn_h Ge_h Gn_w Ge_w [mm]
//! vmf1_r: name mjd ah aw zhd[m] zwd[m] Tm[K] p[hPa] T[degC] e[hPa] (h_orthometric[m])
//! ```
//!
//! Source: `https://vmf.geo.tuwien.ac.at/trop_products/VLBI/{VMF3/VMF3_OP,V3GR/V3GR_OP,VMF1/VMF1_OP}/daily/`,
//! the VMF Data Server of TU Wien (VMF3: Landskron & Boehm 2018, J. Geod. 92, 349; VMF1: Boehm, Werl &
//! Schuh 2006, J. Geophys. Res. 111, doi:10.1029/2005JB003629). How the server asks to be cited: `REFERENCES.md`.
//! The values refer to the station height, so the mapping functions are used without height correction.
//! A station the list lacks is read from the gridded product of the same server ([`crate::vmf_grid`]).
//!
//! **Time interpolation: linear between the two bracketing 6-hourly epochs** (the scheme the product is
//! defined for), applied to ah, aw, zhd, zwd, the gradients and the meteorological values. Epochs
//! outside the loaded span, or inside a gap longer than 6 h, are an error: there is no extrapolation
//! and no holding of the last value. Concatenate the files of consecutive days before parsing to
//! cover an experiment (18 h to 24 h needs the 00 h record of the next day).

use doppio_core::constants::DAY;
use doppio_core::{Error, Result};

/// Which mapping function the `a` coefficients of a site product belong to.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum VmfKind {
    Vmf1,
    Vmf3,
}

/// Longest gap [days] across which records are interpolated (6 h plus rounding slack).
const MAX_GAP: f64 = 0.2501;

/// Site-wise VMF records, stored column-wise and sorted by station, then epoch.
#[derive(Clone, Debug)]
pub struct VmfSite {
    kind: VmfKind,
    has_gradients: bool,
    /// Upper-case station names, ascending; `start[i]..start[i + 1]` are the rows of `names[i]`.
    names: Vec<String>,
    start: Vec<usize>,
    mjd: Vec<f64>,
    /// ah, aw, zhd [m], zwd [m], pressure [Pa], temperature [K], water vapour pressure [Pa],
    /// Gn_h, Ge_h, Gn_w, Ge_w [m].
    cols: [Vec<f64>; 11],
}

/// Zenith quantities of the troposphere at a site: mapping-function `a` coefficients, zenith delays
/// [m] and north/east gradients [m] (hydrostatic and wet). Also used for their time derivatives [1/s].
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Zenith {
    pub ah: f64,
    pub aw: f64,
    pub zhd: f64,
    pub zwd: f64,
    pub gn_h: f64,
    pub ge_h: f64,
    pub gn_w: f64,
    pub ge_w: f64,
}

/// Surface meteorology at a site.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Meteo {
    /// Total pressure [Pa].
    pub pressure: f64,
    /// Temperature [K].
    pub temperature: f64,
    /// Water vapour pressure [Pa].
    pub wvp: f64,
}

/// A site product interpolated to an epoch.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct VmfSample {
    pub zenith: Zenith,
    /// d(zenith)/dt [per second]: the slope of the linear interpolation.
    pub rate: Zenith,
    pub meteo: Meteo,
}

impl VmfSite {
    /// Parse `.vmf3_r` or `.v3gr_r` text (several days may be concatenated; all records must be of
    /// the same flavour).
    pub fn parse_vmf3(text: &str) -> Result<Self> {
        Self::parse(text, VmfKind::Vmf3)
    }

    /// Parse `.vmf1_r` text (legacy VMF1 product; several days may be concatenated).
    pub fn parse_vmf1(text: &str) -> Result<Self> {
        Self::parse(text, VmfKind::Vmf1)
    }

    fn parse(text: &str, kind: VmfKind) -> Result<Self> {
        let what = match kind {
            VmfKind::Vmf1 => "VMF1 site file",
            VmfKind::Vmf3 => "VMF3 site file",
        };
        let mut rows: Vec<(String, [f64; 12])> = Vec::new();
        let mut gradients = None;
        for (no, line) in
            text.lines().enumerate().filter(|(_, l)| !l.trim().is_empty() && !l.starts_with(['!', '#', '%']))
        {
            let bad = |why: &str| Error::parse(what, format!("line {}: {why}", no + 1));
            let (name, rest) = line.split_at_checked(8).ok_or_else(|| bad("too short"))?;
            let v: Vec<f64> = rest
                .split_whitespace()
                .map(str::parse)
                .collect::<std::result::Result<_, _>>()
                .map_err(|_| bad("not a number"))?;
            if v.iter().any(|x| !x.is_finite()) {
                return Err(bad("non-finite value"));
            }
            // column positions of p, T, e after "mjd ah aw zhd zwd", and whether gradients follow
            let (met, has_grad) = match (kind, v.len()) {
                (VmfKind::Vmf3, 8) => (5, false),
                (VmfKind::Vmf3, 12) => (5, true),
                (VmfKind::Vmf1, 9 | 10) => (6, false),
                _ => return Err(bad("unexpected number of columns")),
            };
            if *gradients.get_or_insert(has_grad) != has_grad {
                return Err(bad("records with and without gradients mixed"));
            }
            let mut r = [0.0; 12];
            r[..5].copy_from_slice(&v[..5]); // mjd ah aw zhd zwd
            r[5] = v[met] * 100.0; // hPa -> Pa
            r[6] = v[met + 1] + 273.15; // degC -> K
            r[7] = v[met + 2] * 100.0;
            if has_grad {
                for k in 0..4 {
                    r[8 + k] = v[8 + k] * 1e-3; // mm -> m
                }
            }
            rows.push((name.trim().to_ascii_uppercase(), r));
        }
        if rows.is_empty() {
            return Err(Error::parse(what, "no records"));
        }
        Ok(Self::from_rows(kind, gradients == Some(true), rows))
    }

    /// Records as `(station, [mjd, ah, aw, zhd, zwd, p, T, e, Gn_h, Ge_h, Gn_w, Ge_w])` in SI units.
    pub(crate) fn from_rows(kind: VmfKind, has_gradients: bool, mut rows: Vec<(String, [f64; 12])>) -> Self {
        rows.sort_by(|a, b| a.0.cmp(&b.0).then(a.1[0].total_cmp(&b.1[0])));
        rows.dedup_by(|b, a| a.0 == b.0 && a.1[0] == b.1[0]); // 00 h of a day repeated by a second file
        let mut site = VmfSite {
            kind,
            has_gradients,
            names: Vec::new(),
            start: Vec::new(),
            mjd: Vec::with_capacity(rows.len()),
            cols: Default::default(),
        };
        for (i, (name, r)) in rows.into_iter().enumerate() {
            if site.names.last() != Some(&name) {
                site.names.push(name);
                site.start.push(i);
            }
            site.mjd.push(r[0]);
            for (col, x) in site.cols.iter_mut().zip(&r[1..]) {
                col.push(*x);
            }
        }
        site.start.push(site.mjd.len());
        site
    }

    pub fn kind(&self) -> VmfKind {
        self.kind
    }
    /// Whether the product carries north/east gradients (`.v3gr_r`).
    pub fn has_gradients(&self) -> bool {
        self.has_gradients
    }
    /// Station names (upper case, ascending).
    pub fn stations(&self) -> &[String] {
        &self.names
    }

    /// The product at `mjd` (UTC) for `station` (IVS 8-character name, case-insensitive), linearly
    /// interpolated between the bracketing epochs. Errors: [`Error::Missing`] for an unknown station,
    /// [`Error::OutOfRange`] for an epoch outside the records or inside a gap longer than 6 h.
    pub fn sample(&self, station: &str, mjd: f64) -> Result<VmfSample> {
        let key = station.trim().to_ascii_uppercase();
        let s = self
            .names
            .binary_search(&key)
            .map_err(|_| Error::Missing(format!("station {key} in the VMF site product")))?;
        let (lo, hi) = (self.start[s], self.start[s + 1]);
        let t = &self.mjd[lo..hi];
        let out = |why: String| Error::out_of_range(format!("VMF site product for {key}"), why);
        if t.len() < 2 || mjd < t[0] || mjd > t[t.len() - 1] {
            return Err(out(format!("MJD {mjd:.4} outside the records {:.2}..{:.2}", t[0], t[t.len() - 1])));
        }
        // the interval ending at the first record at or after `mjd`, or (exactly on a record) the one
        // starting there, whichever is not a gap
        let k = t.partition_point(|&x| x < mjd);
        let usable = |&k1: &usize| k1 < t.len() && t[k1 - 1] <= mjd && t[k1] - t[k1 - 1] <= MAX_GAP;
        let Some(k1) = [k.max(1), k + 1].iter().find(|k1| usable(k1)).map(|k1| lo + k1) else {
            return Err(out(format!("MJD {mjd:.4} falls in a gap longer than 6 h")));
        };
        let k0 = k1 - 1;
        let span = self.mjd[k1] - self.mjd[k0];
        let w = (mjd - self.mjd[k0]) / span;
        let value = |c: usize| self.cols[c][k0] + w * (self.cols[c][k1] - self.cols[c][k0]);
        let slope = |c: usize| (self.cols[c][k1] - self.cols[c][k0]) / (span * DAY);
        let zenith = |f: &dyn Fn(usize) -> f64| Zenith {
            ah: f(0),
            aw: f(1),
            zhd: f(2),
            zwd: f(3),
            gn_h: f(7),
            ge_h: f(8),
            gn_w: f(9),
            ge_w: f(10),
        };
        Ok(VmfSample {
            zenith: zenith(&value),
            rate: zenith(&slope),
            meteo: Meteo { pressure: value(4), temperature: value(5), wvp: value(6) },
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const TWO_STATIONS: &str = "\
ONSALA60  56654.00  0.00120000  0.00050000  2.3000  0.0500  1000.00  10.00  5.00
WETTZELL  56654.00  0.00121000  0.00051000  2.1000  0.0700   940.00   0.00  4.00
ONSALA60  56654.25  0.00122000  0.00054000  2.3200  0.0900  1008.00  12.00  7.00
WETTZELL  56654.25  0.00121000  0.00051000  2.1000  0.0700   940.00   0.00  4.00
ONSALA60  56654.75  0.00122000  0.00054000  2.3200  0.0900  1008.00  12.00  7.00
";

    #[test]
    fn linear_interpolation_and_errors() {
        let s = VmfSite::parse_vmf3(TWO_STATIONS).unwrap();
        assert_eq!(s.stations(), ["ONSALA60", "WETTZELL"]);
        assert!(!s.has_gradients());
        // records are reproduced exactly at their epochs
        let a = s.sample("onsala60", 56654.0).unwrap();
        assert_eq!((a.zenith.zhd, a.zenith.zwd, a.zenith.ah), (2.3, 0.05, 0.0012));
        assert_eq!((a.meteo.pressure, a.meteo.temperature, a.meteo.wvp), (1000e2, 283.15, 500.0));
        let b = s.sample("ONSALA60", 56654.25).unwrap();
        assert_eq!((b.zenith.zhd, b.zenith.zwd), (2.32, 0.09));
        // a quarter of the way: exact linear blend, and the slope is the difference over 6 h
        let q = s.sample("ONSALA60", 56654.0625).unwrap();
        assert!((q.zenith.zhd - 2.305).abs() < 1e-15 && (q.zenith.zwd - 0.06).abs() < 1e-15);
        assert!((q.rate.zwd - 0.04 / 21600.0).abs() < 1e-18 && (q.rate.ah - 2e-5 / 21600.0).abs() < 1e-22);
        // unknown station, epoch outside the records, and a 12 h gap are all errors
        assert!(matches!(s.sample("NOWHERE", 56654.1), Err(Error::Missing(_))));
        assert!(matches!(s.sample("WETTZELL", 56654.3), Err(Error::OutOfRange { .. })));
        assert!(matches!(s.sample("ONSALA60", 56654.5), Err(Error::OutOfRange { .. })));
        // a record bordering a gap is usable from its good side (56654.25 above); one isolated by the
        // gap (no interval, hence no rate) is not
        assert!(s.sample("ONSALA60", 56654.75).unwrap_err().to_string().contains("gap"));
        assert!(matches!(s.sample("ONSALA60", 56653.9), Err(Error::OutOfRange { .. })));
    }

    #[test]
    fn rejects_malformed() {
        assert!(VmfSite::parse_vmf3("").is_err());
        assert!(VmfSite::parse_vmf3("ONSALA60  56654 0.0012 0.0005 2.3 0.05 1000 10 5 0.2 0.1 NaN -0.1").is_err());
        assert!(VmfSite::parse_vmf3("ONSALA60  56654.00  0.0012  0.0005  2.3\n").is_err());
        assert!(VmfSite::parse_vmf3("ONSALA60  56654.00  0.0012  0.0005  2.3  x  1000  10  5\n").is_err());
    }
}
