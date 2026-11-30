//! A ground station: identity, piecewise-linear ITRF position with post-seismic deformation,
//! antenna geometry and the per-station model coefficients.

use doppio_core::constants::DAY;
use doppio_core::{Epoch, Error, Result, State, Tt, Vec3};

use crate::antenna::GravityDeformation;
use crate::geodesy::{Geodetic, enu_basis, geodetic_from_itrs};
use crate::ocean_loading::Blq;

/// Julian year [s]: the unit of ITRF velocities ("m/y") and PSD relaxation times.
pub const YEAR: f64 = 365.25 * DAY;

/// Epoch of a decimal year, `2020.0` = 2020-01-01T00:00 (catalogue reference epochs; the
/// fraction is taken in Julian years).
pub fn epoch_from_year(year: f64) -> Epoch<Tt> {
    let whole = year.floor();
    Epoch::from_ymd(whole as i32, 1, 1, (year - whole) * YEAR)
}

/// Antenna mount, named after the orientation of the FIXED axis.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Mount {
    /// Azimuth-elevation (also Nasmyth and beam-waveguide optics): fixed axis vertical.
    AzEl,
    /// Equatorial (hour angle-declination): fixed axis parallel to the Earth's rotation axis.
    Equatorial,
    /// X-Y with the fixed axis horizontal, pointing north-south (IVS `MO_XYNO`).
    XyNorth,
    /// X-Y with the fixed axis horizontal, pointing east-west (IVS `MO_XYEA`).
    XyEast,
    /// The Richmond antenna: an equatorial mount built for latitude 39.06 deg, 0.12 deg west of north.
    Richmond,
}

/// Where the receiver sits (sets the sign-weight of the focal-length term of the thermal model).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Focus {
    Primary,
    Secondary,
}

/// One linear segment of the station motion (an ITRF "SOLN").
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Solution {
    /// ITRS position [m] at `epoch`.
    pub pos: Vec3,
    /// ITRS velocity [m/s].
    pub vel: Vec3,
    /// Reference epoch of `pos`.
    pub epoch: Epoch<Tt>,
    /// Start of validity (`None` = open-ended towards the past).
    pub valid_from: Option<Epoch<Tt>>,
    /// End of validity (`None` = open-ended towards the future).
    pub valid_until: Option<Epoch<Tt>>,
}

/// One term of an ITRF post-seismic deformation model: amplitude [m], relaxation time [s].
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum PsdTerm {
    /// `amp * ln(1 + dt/tau)`
    Log { amp: f64, tau: f64 },
    /// `amp * (1 - exp(-dt/tau))`
    Exp { amp: f64, tau: f64 },
}

/// Post-seismic deformation after one earthquake: terms per local (East, North, Up) component.
#[derive(Clone, Debug, PartialEq)]
pub struct Psd {
    pub quake: Epoch<Tt>,
    pub enu: [Vec<PsdTerm>; 3],
}

/// Antenna dimensions and expansion coefficients of the Nothnagel (2009) thermal-deformation
/// model, as tabulated in the IVS `antenna-info.txt`. Lengths [m], coefficients [1/K].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Thermal {
    pub focus: Focus,
    /// Antenna inside a radome (the structure then follows the inside temperature).
    pub radome: bool,
    /// Reference temperature [K] (GPT value at the site).
    pub t_ref: f64,
    /// Height of the concrete foundation `h_f` and its expansion coefficient.
    pub foundation_height: f64,
    pub foundation_expansion: f64,
    /// Length of the fixed axis `h_p` (top of foundation to the moving axis) and its coefficient.
    pub pillar_height: f64,
    pub pillar_expansion: f64,
    /// Expansion coefficient of the axis-offset structure.
    pub axis_offset_expansion: f64,
    /// Moving axis to antenna vertex `h_v` and its coefficient.
    pub vertex_height: f64,
    pub vertex_expansion: f64,
    /// Subreflector / prime focus above the vertex `h_s` and the coefficient of its legs.
    pub subreflector_height: f64,
    pub subreflector_expansion: f64,
}

/// A ground station. Plain data: every field may be edited (e.g. to attach ocean-loading
/// coefficients or to override an axis offset). `None` means "not known" - the models that need
/// the value fail with [`Error::Missing`] instead of assuming zero.
#[derive(Clone, Debug)]
pub struct Station {
    /// Canonical name: the IVS 8-character name where one exists (e.g. `ONSALA60`).
    pub name: String,
    /// IVS two-letter code (e.g. `On`).
    pub code: Option<String>,
    /// Other names under which the station is known (VEX names, DSN numbers, duplicates).
    pub aliases: Vec<String>,
    /// IERS DOMES number and 4-character CDP/IVS id.
    pub domes: Option<String>,
    pub cdp: Option<String>,
    /// Position segments, ascending in time; at least one.
    pub solutions: Vec<Solution>,
    /// Post-seismic deformation models (ITRF2020), added on top of the linear motion.
    pub psd: Vec<Psd>,
    pub mount: Option<Mount>,
    /// Axis offset [m]: distance between the fixed and the moving axis.
    pub axis_offset: Option<f64>,
    pub thermal: Option<Thermal>,
    pub gravity: Option<GravityDeformation>,
    pub ocean_loading: Option<Blq>,
    /// Where the coordinates and the antenna parameters come from (frame, catalogue, caveats).
    pub provenance: String,
}

impl Station {
    /// A station with a single position solution and nothing else known.
    pub fn new(name: impl Into<String>, solution: Solution, provenance: impl Into<String>) -> Self {
        Station {
            name: name.into(),
            code: None,
            aliases: Vec::new(),
            domes: None,
            cdp: None,
            solutions: vec![solution],
            psd: Vec::new(),
            mount: None,
            axis_offset: None,
            thermal: None,
            gravity: None,
            ocean_loading: None,
            provenance: provenance.into(),
        }
    }

    /// The position solution valid at `tt`: the last one whose `[valid_from, valid_until)` interval
    /// contains the epoch. An epoch that no solution covers is an error: ITRF intervals have gaps
    /// and ends (earthquakes, antenna repairs, decommissioning) across which a position must not
    /// be extrapolated silently.
    pub fn solution(&self, tt: Epoch<Tt>) -> Result<&Solution> {
        if self.solutions.is_empty() {
            return Err(Error::Missing(format!("position of {}", self.name)));
        }
        let covers = |s: &&Solution| s.valid_from.is_none_or(|a| a <= tt) && s.valid_until.is_none_or(|b| tt < b);
        self.solutions.iter().rev().find(covers).ok_or_else(|| {
            Error::out_of_range(
                format!("position of {}", self.name),
                format!("no solution is valid at {tt} [{}]", self.provenance),
            )
        })
    }

    /// Catalogue position [m] and velocity [m/s] in the ITRS at `tt`: linear motion of the valid
    /// solution plus post-seismic deformation and its rate (3e-7 m/s at Mizusawa in the days after
    /// the 2011 Tohoku earthquake, ~1e-9 m/s like plate motion otherwise). No tidal or loading
    /// displacements (see `Site`).
    pub fn itrs_state(&self, tt: Epoch<Tt>) -> Result<State> {
        let s = self.solution(tt)?;
        let (mut pos, mut vel) = (s.pos + s.vel * (tt - s.epoch), s.vel);
        if !self.psd.is_empty() {
            let (mut enu, mut rate) = ([0.0; 3], [0.0; 3]);
            for psd in self.psd.iter().filter(|p| tt > p.quake) {
                let dt = tt - psd.quake;
                for (k, terms) in psd.enu.iter().enumerate() {
                    for term in terms {
                        let (d, r) = match *term {
                            PsdTerm::Log { amp, tau } => (amp * (dt / tau).ln_1p(), amp / (tau + dt)),
                            PsdTerm::Exp { amp, tau } => (amp * -(-dt / tau).exp_m1(), amp / tau * (-dt / tau).exp()),
                        };
                        enu[k] += d;
                        rate[k] += r;
                    }
                }
            }
            let g = geodetic_from_itrs(pos);
            let to_itrs = enu_basis(g.lon, g.lat).transpose();
            pos += to_itrs * Vec3::from(enu);
            vel += to_itrs * Vec3::from(rate);
        }
        Ok(State { pos, vel })
    }

    /// Catalogue position [m] in the ITRS at `tt` (see [`Station::itrs_state`]).
    pub fn itrs_position(&self, tt: Epoch<Tt>) -> Result<Vec3> {
        Ok(self.itrs_state(tt)?.pos)
    }

    /// GRS80 geodetic coordinates of the catalogue position at `tt`.
    pub fn geodetic(&self, tt: Epoch<Tt>) -> Result<Geodetic> {
        Ok(geodetic_from_itrs(self.itrs_position(tt)?))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn solutions_and_psd() {
        let t0 = epoch_from_year(2020.0);
        assert_eq!((t0.day(), t0.sec()), (58_849, 0.0));
        let sol = |x: f64, from: Option<f64>| Solution {
            pos: Vec3::new(x, 0.0, 0.0),
            vel: Vec3::new(0.0, 0.01 / YEAR, 0.0),
            epoch: t0,
            valid_from: from.map(epoch_from_year),
            valid_until: None,
        };
        let mut st = Station::new("TEST", sol(6.4e6, None), "unit test");
        st.solutions[0].valid_until = Some(epoch_from_year(2010.5));
        st.solutions.push(sol(6.4e6 + 1.0, Some(2011.0)));
        // in the gap between the two solutions there is no position
        assert!(st.itrs_position(epoch_from_year(2010.75)).is_err());
        // before the break: first solution, extrapolated backwards from its epoch
        // (2010-01-01 is 3652 days, not 10 Julian years, before 2020-01-01)
        let p = st.itrs_position(epoch_from_year(2010.0)).unwrap();
        assert!((p - Vec3::new(6.4e6, -0.01 * 3652.0 / 365.25, 0.0)).norm() < 1e-9);
        let p = st.itrs_position(epoch_from_year(2021.0)).unwrap();
        assert!((p - Vec3::new(6.4e6 + 1.0, 0.01 * 366.0 / 365.25, 0.0)).norm() < 1e-9);

        // a 10 mm exponential in Up one relaxation time after the quake: 10 (1 - 1/e) mm along +x
        st.psd.push(Psd {
            quake: epoch_from_year(2012.0),
            enu: [vec![], vec![], vec![PsdTerm::Exp { amp: 0.010, tau: YEAR }]],
        });
        let t = epoch_from_year(2012.0) + YEAR;
        let dp = st.itrs_position(t).unwrap().x - (6.4e6 + 1.0);
        assert!((dp - 0.010 * (1.0 - (-1.0f64).exp())).abs() < 1e-9, "{dp}");
        // and its rate is the derivative: amp/tau * exp(-1) along +x, on top of the plate velocity
        let v = st.itrs_state(t).unwrap().vel;
        assert!((v.x - 0.010 / YEAR * (-1.0f64).exp()).abs() < 1e-17 && (v.y - 0.01 / YEAR).abs() < 1e-17);
        let num = (st.itrs_position(t + 1e5).unwrap().x - st.itrs_position(t - 1e5).unwrap().x) / 2e5;
        assert!((v.x - num).abs() < 1e-13, "{} vs {num}", v.x);
        st.solutions.clear();
        assert!(st.itrs_position(t0).is_err());
    }
}
