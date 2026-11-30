//! ITRS -> GCRS rotation, CIO based (IAU 2006/2000A by default), with its exact time derivative.
//!
//! `m = P(X, Y) Rz(s - ERA - s') Ry(xp) Rx(yp)` where `P Rz(s)` is the transpose of the
//! celestial-to-intermediate matrix (ERFA `c2ixys`), `Rz(-ERA)` the Earth rotation and
//! `Rz(-s') Ry(xp) Rx(yp)` the transpose of the polar-motion matrix (ERFA `pom00`). X, Y, s and s'
//! come from `sofars`, ERA from [`earth_rotation_angle`]; every factor is differentiated analytically.

use std::cell::RefCell;

use doppio_core::constants::{ARCSEC, DAY, JULIAN_CENTURY};
use doppio_core::{EarthOrientation, Epoch, Mat3, Result, Rotation, Tt, Ut1};

use crate::eop::{Eop, EopSeries};
use crate::fundarg::TideArgs;
use crate::subdaily::{OceanTideModel, SubDaily, libration_pm, libration_ut1, ocean_tides};

/// Excess of the ERA rate over one turn per UT1 day [turns/day] (IAU 2000 B1.8:
/// 1.00273781191135448 turns per UT1 day), and what f64 loses of it.
const ERA_K: f64 = 0.002_737_811_911_354_48;
const ERA_K_LO: f64 = 1.196_960_640_430_688_6e-19;
/// dERA/dUT1 [rad per UT1 second].
pub const ERA_RATE: f64 = std::f64::consts::TAU * (1.0 + ERA_K) / DAY;
/// Rate of the TIO locator s' [rad/s]: -47 uas per Julian century.
const SP_RATE: f64 = -47e-6 * ARCSEC / (JULIAN_CENTURY * DAY);

/// Precession-nutation model for the CIP coordinates X, Y and the CIO locator s.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum NutationModel {
    /// IAU 2006 precession + IAU 2000A nutation (IERS Conventions 2010): what the C04 and
    /// finals2000A celestial pole offsets refer to.
    #[default]
    Iau2006A,
    /// IAU 2000A precession-nutation (IERS Conventions 2003), as in pypride (`iau_xys00a_fort`,
    /// vintlib.py:5804). Combined with dX, dY referred to IAU 2006/2000A it misplaces the pole by
    /// the model difference: 0.06 mas in 2011, 0.08 mas in 2014, 0.20 mas in 2027.
    Iau2000A,
}

/// Options of [`EarthModel`]. The default is the correct, current model; `legacy_*` switches
/// reproduce individual pypride defects.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct EarthOptions {
    pub nutation: NutationModel,
    pub ocean_tides: OceanTideModel,
    /// Apply libration: diurnal in polar motion and semidiurnal in UT1.
    pub libration: bool,
    /// pypride applied the polar-motion libration (`PM_GRAVI`, vintlib.py:2957) but no UT1
    /// libration (`eop_iers`, vintlib.py:2576-2653): up to 2.7 us of UT1 = 1.3 mm at the equator.
    pub legacy_no_ut1_libration: bool,
    /// pypride's `ter2cel` (vintlib.py:5693-5714): `dm` is the central difference of the matrix over
    /// +-1 s with the EOP held fixed, so LOD, the sub-daily UT1 rate and the polar-motion and
    /// pole-offset rates are missing. Measured for 2013-12-28/29: the velocity of an equatorial
    /// station is off by up to 9e-6 m/s (0.25 mHz of one-way X-band Doppler), of which LOD is 7.6e-6,
    /// the tidal UT1 rate 2.4e-6 and the polar-motion rate 2.4e-6; the differencing itself
    /// contributes 4.3e-7 m/s (W^2 h^2 / 6 = 8.9e-10 of the rotation velocity).
    pub legacy_frozen_eop_rate: bool,
    /// pypride's `eop_iers` (vintlib.py:2612, 2628): UT1-UTC interpolated straight across leap
    /// seconds and without zonal-tide regularisation, see [`EopSeries::at_legacy_ut1_utc`].
    pub legacy_ut1_utc_interpolation: bool,
}

impl Default for EarthOptions {
    fn default() -> Self {
        EarthOptions {
            nutation: NutationModel::Iau2006A,
            ocean_tides: OceanTideModel::DesaiSibois2016,
            libration: true,
            legacy_no_ut1_libration: false,
            legacy_frozen_eop_rate: false,
            legacy_ut1_utc_interpolation: false,
        }
    }
}

impl EarthOptions {
    /// Everything as in pypride: IAU 2000A, IERS 2010 ocean tides, polar-motion libration only,
    /// frozen-EOP finite-difference rate, UT1-UTC interpolation.
    pub fn legacy() -> Self {
        EarthOptions {
            nutation: NutationModel::Iau2000A,
            ocean_tides: OceanTideModel::Iers2010,
            libration: true,
            legacy_no_ut1_libration: true,
            legacy_frozen_eop_rate: true,
            legacy_ut1_utc_interpolation: true,
        }
    }
}

/// The complete instantaneous Earth orientation: explicit EOP values and their rates per SI
/// second (of TT), sub-daily terms included.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Orientation {
    pub tt: Epoch<Tt>,
    /// UT1 of the same instant.
    pub ut1: Epoch<Ut1>,
    /// d(UT1 - TAI)/dt [s/s]: -LOD/86400 plus the tidal rates.
    pub ut1_rate: f64,
    /// Polar motion [rad] and rates [rad/s].
    pub xp: f64,
    pub yp: f64,
    pub xp_rate: f64,
    pub yp_rate: f64,
    /// Celestial pole offsets [rad] and rates [rad/s], added to the model X, Y.
    pub dx: f64,
    pub dy: f64,
    pub dx_rate: f64,
    pub dy_rate: f64,
}

// ---------------------------------------------------------------------------------------------
// CIP coordinates

/// Spacing of the X, Y, s nodes [s] (1/8 day) and number of nodes of the interpolant.
const CIP_STEP: f64 = 10_800.0;
const CIP_PER_DAY: i64 = 8;
const CIP_NODES: usize = 8;
/// Nodes remembered per thread (8 days of contiguous epochs, or several separate windows).
const CIP_STORE: usize = 64;

/// Per-thread memory of X, Y, s: the window used last and a ring of recently computed nodes.
/// Node `k` is at TT MJD `k / 8`.
struct CipCache {
    window: Option<(NutationModel, i64, [[f64; 3]; CIP_NODES])>,
    nodes: Vec<(NutationModel, i64, [f64; 3])>,
    next: usize,
}

thread_local! {
    static CIP_CACHE: RefCell<CipCache> = const { RefCell::new(CipCache { window: None, nodes: Vec::new(), next: 0 }) };
}

impl CipCache {
    fn node(&mut self, nutation: NutationModel, k: i64) -> [f64; 3] {
        if let Some(n) = self.nodes.iter().find(|n| n.0 == nutation && n.1 == k) {
            return n.2;
        }
        let d1 = 2_400_000.5 + k.div_euclid(CIP_PER_DAY) as f64;
        let d2 = k.rem_euclid(CIP_PER_DAY) as f64 / CIP_PER_DAY as f64;
        let (x, y, s) = match nutation {
            NutationModel::Iau2006A => sofars::pnp::xys06a(d1, d2),
            NutationModel::Iau2000A => sofars::pnp::xys00a(d1, d2),
        };
        if self.nodes.len() < CIP_STORE {
            self.nodes.push((nutation, k, [x, y, s]));
        } else {
            self.nodes[self.next] = (nutation, k, [x, y, s]);
            self.next = (self.next + 1) % CIP_STORE;
        }
        [x, y, s]
    }

    /// The eight nodes `k0..k0 + 8`.
    fn window(&mut self, nutation: NutationModel, k0: i64) -> [[f64; 3]; CIP_NODES] {
        match self.window {
            Some((n, k, xys)) if n == nutation && k == k0 => xys,
            _ => {
                let xys = std::array::from_fn(|i| self.node(nutation, k0 + i as i64));
                self.window = Some((nutation, k0, xys));
                xys
            }
        }
    }
}

/// Lagrange basis on the nodes -3, -2, ..., 4 and its derivative at `u` (in node spacings).
fn cip_basis(u: f64) -> [(f64, f64); CIP_NODES] {
    let d: [f64; CIP_NODES] = std::array::from_fn(|j| u - (j as f64 - 3.0));
    std::array::from_fn(|i| {
        let (mut num, mut dnum, mut den) = (1.0, 0.0, 1.0);
        for j in (0..CIP_NODES).filter(|&j| j != i) {
            dnum = dnum * d[j] + num;
            num *= d[j];
            den *= i as f64 - j as f64;
        }
        (num / den, dnum / den)
    })
}

/// CIP coordinates X, Y and CIO locator s [rad] of the precession-nutation model (no celestial
/// pole offsets) and their rates [rad/s] at `tt`.
///
/// `sofars` `xys06a` costs 19 us (2900 trigonometric terms), so X, Y, s are evaluated on a fixed
/// grid (TT MJD multiples of 1/8 day) and interpolated with an 8-point Lagrange polynomial; nodes
/// are remembered per thread. The grid is absolute, so results do not depend on the call history.
/// The interpolant agrees with the direct series to 3e-16 rad (test `cip_interpolation`), i.e. to
/// the round-off of the series itself, and its derivative is the rate returned here, which makes
/// `dm` exactly consistent with `m`.
// ponytail: 64 remembered nodes per thread; a caller cycling through more than ~8 widely separated
// epochs pays 19 us per missing node (still correct). Upgrade path: a larger or shared node store.
pub fn cip(nutation: NutationModel, tt: Epoch<Tt>) -> ([f64; 3], [f64; 3]) {
    let j = (tt.sec() / CIP_STEP).floor();
    let k0 = i64::from(tt.day()) * CIP_PER_DAY + j as i64 - 3;
    let xys = CIP_CACHE.with_borrow_mut(|cache| cache.window(nutation, k0));
    let mut v = [0.0; 3];
    let mut dv = [0.0; 3];
    for (node, (w, dw)) in xys.iter().zip(cip_basis(tt.sec() / CIP_STEP - j)) {
        for c in 0..3 {
            v[c] += w * node[c];
            dv[c] += dw * node[c];
        }
    }
    (v, dv.map(|r| r / CIP_STEP))
}

// ---------------------------------------------------------------------------------------------
// rotation

/// Earth rotation angle [rad, 0..2pi) at `ut1`: `2pi (0.7790572732640 + 1.00273781191135448 Tu)`,
/// Tu = UT1 days since J2000.0 (IAU 2000 B1.8), accurate to 3e-15 rad.
///
/// SOFA/ERFA `era00` forms `0.0027378 * Tu` (~30 turns) in one f64, which quantises the angle at
/// 2-5e-14 rad (0.3 um at the equator, and visible as noise in anything differenced over seconds).
/// Here the whole turns are removed first: the product with the day number is formed exactly (FMA),
/// its fraction taken, and only then are the terms summed. Agrees with ERFA to that round-off of
/// ERFA and with exact rational arithmetic to 3e-15 rad (test `earth_rotation_angle`).
pub fn earth_rotation_angle(ut1: Epoch<Ut1>) -> f64 {
    let d = f64::from(ut1.day() - 51_544) - 0.5; // days from J2000.0 to 0h of the UT1 day: exact
    let f = ut1.sec() / DAY;
    let hi = ERA_K * d;
    let lo = ERA_K.mul_add(d, -hi) + ERA_K_LO * d;
    // 0.7790572732640 + frac(d) = 1.2790572732640
    let turns = (lo + ERA_K * f) + hi.fract() + f + 1.279_057_273_264_0;
    turns.rem_euclid(1.0) * std::f64::consts::TAU
}

/// d/da of [`Mat3::rot_x`], [`Mat3::rot_y`], [`Mat3::rot_z`].
fn d_rot_x(a: f64) -> Mat3 {
    let (s, c) = a.sin_cos();
    Mat3([[0.0, 0.0, 0.0], [0.0, -s, c], [0.0, -c, -s]])
}
fn d_rot_y(a: f64) -> Mat3 {
    let (s, c) = a.sin_cos();
    Mat3([[-s, 0.0, -c], [0.0, 0.0, 0.0], [c, 0.0, -s]])
}
fn d_rot_z(a: f64) -> Mat3 {
    let (s, c) = a.sin_cos();
    Mat3([[-s, c, 0.0], [-c, -s, 0.0], [0.0, 0.0, 0.0]])
}

/// ITRS -> GCRS rotation and its exact derivative per SI second of TT for an explicit orientation.
pub fn rotation_from(nutation: NutationModel, o: &Orientation) -> Rotation {
    let (c, dc) = cip(nutation, o.tt);
    let (x, y, s) = (c[0] + o.dx, c[1] + o.dy, c[2]);
    let (vx, vy, vs) = (dc[0] + o.dx_rate, dc[1] + o.dy_rate, dc[2]);

    // P(X, Y): the rotation taking the GCRS pole onto the CIP, P = Rz(-E) Ry(-d) Rz(E) in the
    // notation of ERFA c2ixys, written without the angles (IERS Conventions 2010 eq. 5.10)
    let z = (1.0 - x * x - y * y).sqrt();
    let a = 1.0 / (1.0 + z);
    let vz = -(x * vx + y * vy) / z;
    let va = -a * a * vz;
    let p = Mat3([[1.0 - a * x * x, -a * x * y, x], [-a * x * y, 1.0 - a * y * y, y], [-x, -y, z]]);
    let dxy = -(va * x * y + a * (vx * y + x * vy));
    let dp = Mat3([
        [-(va * x * x + 2.0 * a * x * vx), dxy, vx],
        [dxy, -(va * y * y + 2.0 * a * y * vy), vy],
        [-vx, -vy, vz],
    ]);

    // CIO locator, Earth rotation angle and TIO locator combine into one rotation about z
    let (t1, t2) = o.tt.jd2();
    let theta = s - earth_rotation_angle(o.ut1) - sofars::pnp::sp00(t1, t2);
    let vtheta = vs - ERA_RATE * (1.0 + o.ut1_rate) - SP_RATE;
    let (rz, ry, rx) = (Mat3::rot_z(theta), Mat3::rot_y(o.xp), Mat3::rot_x(o.yp));
    let (drz, dry, drx) = (d_rot_z(theta) * vtheta, d_rot_y(o.xp) * o.xp_rate, d_rot_x(o.yp) * o.yp_rate);

    let w = ry * rx;
    Rotation { m: p * rz * w, dm: (dp * rz + p * drz) * w + p * rz * (dry * rx + ry * drx) }
}

/// ITRS -> GCRS rotation matrix (IAU 2006/2000A, CIO based) for explicit EOP values:
/// `tt` and `ut1` of the same instant, polar motion `xp`, `yp` [rad] and celestial pole offsets
/// `dx`, `dy` [rad]. Equivalent to the transpose of ERFA `c2tcio(c2ixys(X+dx, Y+dy, s), era00,
/// pom00(xp, yp, sp00))` with `(X, Y, s) = xys06a`.
pub fn itrs_to_gcrs(tt: Epoch<Tt>, ut1: Epoch<Ut1>, xp: f64, yp: f64, dx: f64, dy: f64) -> Mat3 {
    matrix(NutationModel::Iau2006A, tt, ut1, xp, yp, dx, dy)
}

fn matrix(nutation: NutationModel, tt: Epoch<Tt>, ut1: Epoch<Ut1>, xp: f64, yp: f64, dx: f64, dy: f64) -> Mat3 {
    let o =
        Orientation { tt, ut1, ut1_rate: 0.0, xp, yp, xp_rate: 0.0, yp_rate: 0.0, dx, dy, dx_rate: 0.0, dy_rate: 0.0 };
    rotation_from(nutation, &o).m
}

// ---------------------------------------------------------------------------------------------
// the model

/// Earth orientation from a daily EOP series plus sub-daily models.
#[derive(Clone, Debug, PartialEq)]
pub struct EarthModel {
    pub eop: EopSeries,
    pub options: EarthOptions,
}

impl EarthModel {
    /// A model over `eop` with the given options.
    pub fn new(eop: EopSeries, options: EarthOptions) -> Self {
        EarthModel { eop, options }
    }

    /// Daily-series EOP at `tt` (no sub-daily terms), with the provenance class of the data used.
    pub fn eop_at(&self, tt: Epoch<Tt>) -> Result<Eop> {
        let utc = tt.to_utc();
        if self.options.legacy_ut1_utc_interpolation { self.eop.at_legacy_ut1_utc(utc) } else { self.eop.at(utc) }
    }

    /// Sub-daily terms (ocean tides and libration, per the options) at `tt`; `ut1` is UT1 of the
    /// same instant (the daily value is accurate enough: 60 us changes the result by < 1e-8).
    pub fn sub_daily(&self, tt: Epoch<Tt>, ut1: Epoch<Ut1>) -> SubDaily {
        let args = TideArgs::new(tt, ut1);
        let mut sd = ocean_tides(self.options.ocean_tides, &args);
        if self.options.libration {
            sd = sd + libration_pm(&args);
            if !self.options.legacy_no_ut1_libration {
                sd = sd + libration_ut1(&args);
            }
        }
        sd
    }

    /// The complete orientation at `tt`: interpolated daily EOP plus sub-daily terms, with rates.
    pub fn orientation(&self, tt: Epoch<Tt>) -> Result<Orientation> {
        let e = self.eop_at(tt)?;
        let tai = tt.to_tai();
        let ut1 = Epoch::<Ut1>::new(tai.day(), tai.sec() + e.ut1_tai);
        let sd = self.sub_daily(tt, ut1);
        Ok(Orientation {
            tt,
            ut1: ut1 + sd.dut1,
            ut1_rate: e.ut1_rate + sd.dut1_rate,
            xp: e.xp + sd.dxp,
            yp: e.yp + sd.dyp,
            xp_rate: e.xp_rate + sd.dxp_rate,
            yp_rate: e.yp_rate + sd.dyp_rate,
            dx: e.dx,
            dy: e.dy,
            dx_rate: e.dx_rate,
            dy_rate: e.dy_rate,
        })
    }
}

impl EarthOrientation for EarthModel {
    fn rotation(&self, tt: Epoch<Tt>) -> Result<Rotation> {
        let o = self.orientation(tt)?;
        let mut r = rotation_from(self.options.nutation, &o);
        if self.options.legacy_frozen_eop_rate {
            let m = |dt: f64| matrix(self.options.nutation, o.tt + dt, o.ut1 + dt, o.xp, o.yp, o.dx, o.dy);
            r.dm = (m(1.0) - m(-1.0)) * 0.5;
        }
        Ok(r)
    }

    fn polar_motion(&self, tt: Epoch<Tt>) -> Result<(f64, f64)> {
        let e = self.eop_at(tt)?;
        Ok((e.xp, e.yp))
    }
}
