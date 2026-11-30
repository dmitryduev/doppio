//! `Site` as a `GroundSite`: velocity against the numerical derivative of position with mock
//! Earth orientation and ephemeris, real Sun/Moon geometry on the GR035 day, and the size of the
//! legacy displacement defects.

mod common;

use std::sync::Arc;

use common::{f, fixture, test_data};
use doppio_core::constants::{ARCSEC, C};
use doppio_core::{
    Body, EarthOrientation, Ephemeris, Epoch, Error, GroundSite, Mat3, Result, Rotation, State, Tdb, Tt, Vec3,
};
use doppio_station::pole_tide::{mean_pole_2010, pole_tide, pole_tide_legacy, secular_pole};
use doppio_station::{DisplacementOptions, Geocentre, Site, Station, StationCatalog};

/// One-way X-band Doppler [mHz] of a line-of-sight velocity [m/s].
const MHZ_PER_M_S: f64 = 8.4e9 / C * 1e3;

/// Earth orientation mock: a fixed orientation `m0` at `t0` followed by uniform rotation about
/// the ITRS z-axis; constant polar motion.
struct Spin {
    m0: Mat3,
    t0: Epoch<Tt>,
    omega: f64,
    pole: (f64, f64),
}

impl EarthOrientation for Spin {
    fn rotation(&self, tt: Epoch<Tt>) -> Result<Rotation> {
        let (s, c) = (self.omega * (tt - self.t0)).sin_cos();
        // ITRS axes turned eastwards by the rotation angle, and the time derivative of that
        let rz = Mat3([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]]);
        let drz = Mat3([[-s, -c, 0.0], [c, -s, 0.0], [0.0, 0.0, 0.0]]) * self.omega;
        Ok(Rotation { m: self.m0 * rz, dm: self.m0 * drz })
    }
    fn polar_motion(&self, _tt: Epoch<Tt>) -> Result<(f64, f64)> {
        Ok(self.pole)
    }
}

/// Ephemeris mock: Sun and Moon on inclined circular geocentric orbits, the Earth itself moving
/// (so that a missing "minus Earth" would show).
struct Circular;

impl Ephemeris for Circular {
    fn state(&self, body: Body, tdb: Epoch<Tdb>) -> Result<State> {
        let t = tdb - Epoch::<Tdb>::from_ymd(2013, 12, 29, 0.0);
        let earth = State {
            pos: Vec3::new(1.0e11, 5.0e10, 0.0) + Vec3::new(-1.0e4, 2.8e4, 0.0) * t,
            vel: Vec3::new(-1.0e4, 2.8e4, 0.0),
        };
        let orbit = |radius: f64, rate: f64, phase: f64, incl: f64| {
            let (s, c) = (phase + rate * t).sin_cos();
            let tilt = Mat3::rot_x(-incl);
            State {
                pos: earth.pos + tilt * Vec3::new(radius * c, radius * s, 0.0),
                vel: earth.vel + tilt * Vec3::new(-radius * rate * s, radius * rate * c, 0.0),
            }
        };
        match body {
            Body::EARTH => Ok(earth),
            Body::SUN => Ok(orbit(1.496e11, 1.991e-7, 4.7, 0.409)),
            Body::MOON => Ok(orbit(3.844e8, 2.662e-6, 1.1, 0.49)),
            other => Err(Error::Missing(format!("{other} in the mock ephemeris"))),
        }
    }
    fn gm(&self, body: Body) -> Result<f64> {
        Err(Error::Missing(format!("GM of {body}")))
    }
    fn tdb_minus_tt(&self, _tt: Epoch<Tt>) -> f64 {
        0.0
    }
}

/// Tabulated DE440s states of the Sun, Moon and Earth (fixture), cubic Hermite interpolation
/// (error < 1e-4 m for the Moon at 900 s spacing).
struct Table {
    start: Epoch<Tdb>,
    step: f64,
    sun: Vec<State>,
    moon: Vec<State>,
    earth: Vec<State>,
}

impl Table {
    fn load(fx: &serde_json::Value) -> Self {
        let states = |k: &str| -> Vec<State> {
            fx["bodies"][k]
                .as_array()
                .unwrap()
                .iter()
                .map(|s| State {
                    pos: Vec3::new(f(&s[0]), f(&s[1]), f(&s[2])),
                    vel: Vec3::new(f(&s[3]), f(&s[4]), f(&s[5])),
                })
                .collect()
        };
        Table {
            start: Epoch::new(fx["start_mjd"].as_i64().unwrap() as i32, f(&fx["start_sec"])),
            step: f(&fx["step_s"]),
            sun: states("sun"),
            moon: states("moon"),
            earth: states("earth"),
        }
    }
}

impl Ephemeris for Table {
    fn state(&self, body: Body, tdb: Epoch<Tdb>) -> Result<State> {
        let table = match body {
            Body::SUN => &self.sun,
            Body::MOON => &self.moon,
            Body::EARTH => &self.earth,
            other => return Err(Error::Missing(format!("{other} in the test table"))),
        };
        let x = (tdb - self.start) / self.step;
        let i = x.floor() as usize;
        if x < 0.0 || i + 1 >= table.len() {
            return Err(Error::out_of_range("test ephemeris table", format!("{tdb}")));
        }
        let (a, b, u, h) = (table[i], table[i + 1], x - i as f64, self.step);
        let (u2, u3) = (u * u, u * u * u);
        let pos = a.pos * (2.0 * u3 - 3.0 * u2 + 1.0)
            + a.vel * (h * (u3 - 2.0 * u2 + u))
            + b.pos * (-2.0 * u3 + 3.0 * u2)
            + b.vel * (h * (u3 - u2));
        let vel = (a.pos - b.pos) * ((6.0 * u2 - 6.0 * u) / h)
            + a.vel * (3.0 * u2 - 4.0 * u + 1.0)
            + b.vel * (3.0 * u2 - 2.0 * u);
        Ok(State { pos, vel })
    }
    fn gm(&self, body: Body) -> Result<f64> {
        Err(Error::Missing(format!("GM of {body}")))
    }
    fn tdb_minus_tt(&self, _tt: Epoch<Tt>) -> f64 {
        0.0
    }
}

fn catalogue() -> StationCatalog {
    let mut cat = StationCatalog::builtin().unwrap();
    assert_eq!(cat.apply_blq(&test_data("tpxo72_sample.blq")).unwrap(), 20);
    cat
}

fn mock_spin() -> Arc<Spin> {
    let m0 = Mat3::rot_z(-1.3) * Mat3::rot_x(0.002) * Mat3::rot_y(-0.001);
    Arc::new(Spin {
        m0,
        t0: Epoch::from_ymd(2013, 12, 29, 0.0),
        omega: 7.292115e-5,
        pole: (0.21 * ARCSEC, 0.43 * ARCSEC),
    })
}

/// Fourth-order central difference of a vector function of time.
fn derivative(mut p: impl FnMut(Epoch<Tt>) -> Vec3, t: Epoch<Tt>, h: f64) -> Vec3 {
    (p(t - 2.0 * h) - p(t + 2.0 * h) + (p(t + h) - p(t - h)) * 8.0) / (12.0 * h)
}

/// The GroundSite velocity is the time derivative of the GroundSite position, with every
/// displacement (solid tide, pole tide, ocean loading) and the plate motion switched on.
///
/// (a) GCRS state: 4th-order difference over +-20/40 s. Positions are 6.4e6 m (ulp 1e-9 m), so the
///     numerical derivative is good to ~3e-10 m/s (round-off) + 7e-11 (truncation): tolerance
///     1e-9 m/s = 0.03 uHz at X band - 4 orders below the tidal rate that pypride dropped.
/// (b) Displacement rates alone (numbers of 0.1 m, round-off 1e-17): the solid-tide rate is itself
///     a +-5 s central difference with linearised body motion, good to a few 1e-12 m/s;
///     tolerance 2e-11 m/s. The ocean-loading rate is analytic: 1e-12 m/s.
#[test]
fn velocity_is_derivative_of_position() {
    let cat = catalogue();
    let (eop, eph) = (mock_spin(), Arc::new(Circular));
    let (mut worst, mut worst_tide, mut worst_otl, mut max_tide_rate): (f64, f64, f64, f64) = (0.0, 0.0, 0.0, 0.0);
    let mut largest = [0.0f64; 3];
    for name in ["ONSALA60", "HARTRAO", "HOBART26", "KUNMING", "PIETOWN"] {
        let site = Site::new(cat.get(name).unwrap().clone(), eop.clone(), eph.clone(), DisplacementOptions::default())
            .unwrap();
        for k in 0..9 {
            let tt = Epoch::<Tt>::from_ymd(2013, 12, 29, 3_000.0 + 9_000.0 * k as f64);
            let state = site.gcrs_state(tt).unwrap();
            let num = derivative(|t| site.gcrs_state(t).unwrap().pos, tt, 20.0);
            worst = worst.max((state.vel - num).norm());
            // sanity: the bulk is Earth rotation, ~300-460 m/s
            assert!(state.vel.norm() > 200.0 && state.vel.norm() < 470.0 && (state.pos.norm() - 6.37e6).abs() < 1e4);

            let d = site.displacements(tt).unwrap();
            let tide = derivative(|t| site.displacements(t).unwrap().solid_tide.pos, tt, 30.0);
            let otl = derivative(|t| site.displacements(t).unwrap().ocean_loading.pos, tt, 30.0);
            worst_tide = worst_tide.max((d.solid_tide.vel - tide).norm());
            worst_otl = worst_otl.max((d.ocean_loading.vel - otl).norm());
            max_tide_rate = max_tide_rate.max(d.solid_tide.vel.norm());
            for (k, term) in [d.solid_tide, d.pole_tide, d.ocean_loading].iter().enumerate() {
                largest[k] = largest[k].max(term.pos.norm());
            }
            assert_eq!(d.pole_tide.vel, Vec3::ZERO);
        }
    }
    eprintln!(
        "GroundSite velocity vs numerical derivative: GCRS {worst:.1e} m/s; solid-tide rate {worst_tide:.1e} m/s \
         (rate up to {max_tide_rate:.1e} m/s); ocean-loading rate {worst_otl:.1e} m/s"
    );
    assert!(worst < 1e-9 && worst_tide < 2e-11 && worst_otl < 1e-12);
    // all three displacements were really in play: solid tide dm, pole tide and ocean loading mm-cm
    assert!(max_tide_rate > 1e-5 && largest[0] > 0.1 && largest[1] > 3e-3 && largest[2] > 5e-3, "{largest:?}");
}

/// Each displacement is individually switchable, a missing BLQ is an error rather than a silent
/// zero, and the geocentre is at rest.
#[test]
fn options_and_failure_modes() {
    let cat = catalogue();
    let (eop, eph) = (mock_spin(), Arc::new(Circular));
    let tt = Epoch::<Tt>::from_ymd(2013, 12, 29, 40_000.0);
    let st = cat.get("WETTZELL").unwrap().clone();
    let all = Site::new(st.clone(), eop.clone(), eph.clone(), DisplacementOptions::default()).unwrap();
    let d = all.displacements(tt).unwrap();
    let off = DisplacementOptions { solid_tide: false, pole_tide: false, ocean_loading: false, ..Default::default() };
    type Pick = fn(&doppio_station::Displacements) -> State;
    let terms: [(DisplacementOptions, Pick); 3] = [
        (DisplacementOptions { solid_tide: true, ..off }, |d| d.solid_tide),
        (DisplacementOptions { pole_tide: true, ..off }, |d| d.pole_tide),
        (DisplacementOptions { ocean_loading: true, ..off }, |d| d.ocean_loading),
    ];
    for (options, pick) in terms {
        let one = Site::new(st.clone(), eop.clone(), eph.clone(), options).unwrap().displacements(tt).unwrap();
        assert_eq!(pick(&one), pick(&d));
        assert_eq!(one.total(), pick(&d));
    }
    // all off: the GCRS state is the rotated catalogue position
    let bare = Site::new(st.clone(), eop.clone(), eph.clone(), off).unwrap();
    let rot = eop.rotation(tt).unwrap();
    let cat_state = st.itrs_state(tt).unwrap();
    assert_eq!(bare.gcrs_state(tt).unwrap().pos, rot.m * cat_state.pos);
    assert!((all.gcrs_state(tt).unwrap().pos - bare.gcrs_state(tt).unwrap().pos - rot.m * d.total().pos).norm() < 2e-9);

    // no BLQ coefficients: fail loudly unless ocean loading is explicitly switched off
    let no_blq = StationCatalog::builtin().unwrap().get("WETTZELL").unwrap().clone();
    assert!(Site::new(no_blq.clone(), eop.clone(), eph.clone(), DisplacementOptions::default()).is_err());
    assert!(
        Site::new(no_blq, eop.clone(), eph.clone(), DisplacementOptions { ocean_loading: false, ..Default::default() })
            .is_ok()
    );
    // an epoch without a valid ITRF solution is an error too (DSS15 after the 2010 earthquake)
    let dss15 = Site::new(cat.get("DSS15").unwrap().clone(), eop.clone(), eph.clone(), off).unwrap();
    assert!(dss15.gcrs_state(tt).is_err());

    assert_eq!(Geocentre.gcrs_state(tt).unwrap(), State::default());
    let sites: Vec<Box<dyn GroundSite>> = vec![Box::new(Geocentre), Box::new(all)];
    assert!(sites[1].gcrs_state(tt).unwrap().pos.norm() > 6.3e6);
}

fn real_day() -> (Arc<Spin>, Arc<Table>) {
    let fx = fixture("ephem_2013_363.json");
    let m: Vec<f64> = fx["m0"].as_array().unwrap().iter().flat_map(|r| r.as_array().unwrap().iter().map(f)).collect();
    let spin = Spin {
        m0: Mat3([[m[0], m[1], m[2]], [m[3], m[4], m[5]], [m[6], m[7], m[8]]]),
        t0: Epoch::new(fx["m0_mjd"].as_i64().unwrap() as i32, f(&fx["m0_sec"])),
        omega: f(&fx["omega_rad_s"]),
        pole: (f(&fx["xp_rad"]), f(&fx["yp_rad"])),
    };
    (Arc::new(spin), Arc::new(Table::load(&fx)))
}

/// `legacy_frozen_tide_rate` with the real Sun and Moon (DE440s) on 2013-12-29, the day of the
/// GR035 Phobos fly-by experiment: pypride's station velocity lacked the Earth-fixed rate of the
/// step-1 solid tide. Printed per station: the largest tidal rate and the largest velocity error
/// over the day, as m/s and as one-way X-band Doppler for a source at the zenith (the rate is
/// almost purely radial).
#[test]
fn legacy_frozen_tide_rate_size() {
    let cat = catalogue();
    let (eop, eph) = real_day();
    let legacy = DisplacementOptions { legacy_frozen_tide_rate: true, ocean_loading: false, ..Default::default() };
    let correct = DisplacementOptions { ocean_loading: false, ..Default::default() };
    let mut overall: f64 = 0.0;
    for name in ["EFLSBERG", "ONSALA60", "YEBES40M", "BADARY", "HARTRAO", "NWNORCIA", "DSS63", "PIETOWN", "TIANMA65"] {
        let st = cat.get(name).unwrap().clone();
        let good = Site::new(st.clone(), eop.clone(), eph.clone(), correct).unwrap();
        let bad = Site::new(st, eop.clone(), eph.clone(), legacy).unwrap();
        let up = good.enu().row(2);
        let (mut max_rate, mut max_err, mut max_radial, mut max_disp): (f64, f64, f64, f64) = (0.0, 0.0, 0.0, 0.0);
        for k in 0..288 {
            let tt = Epoch::<Tt>::from_ymd(2013, 12, 29, 300.0 * k as f64);
            let (g, b) = (good.gcrs_state(tt).unwrap(), bad.gcrs_state(tt).unwrap());
            assert!((g.pos - b.pos).norm() == 0.0); // positions are untouched by the switch
            let d = good.displacements(tt).unwrap().solid_tide;
            max_rate = max_rate.max(d.vel.norm());
            max_radial = max_radial.max(d.vel.dot(up).abs());
            max_disp = max_disp.max(d.pos.norm());
            max_err = max_err.max((g.vel - b.vel).norm());
            // what the legacy velocity keeps is only the mm-level step-2 rate
            assert!(bad.displacements(tt).unwrap().solid_tide.vel.norm() < 1e-6);
        }
        // real geometry: the velocity is still the derivative of the position (see the mock test)
        let tt = Epoch::<Tt>::from_ymd(2013, 12, 29, 43_650.0);
        let num = derivative(|t| good.gcrs_state(t).unwrap().pos, tt, 20.0);
        assert!((good.gcrs_state(tt).unwrap().vel - num).norm() < 1e-9);
        assert!((bad.gcrs_state(tt).unwrap().vel - num).norm() > 1e-6);
        eprintln!(
            "legacy_frozen_tide_rate {name:9}: tide up to {:.0} mm, rate up to {:.2e} m/s (radial {:.2e}); velocity error up to \
             {max_err:.2e} m/s = {:.2} mHz",
            max_disp * 1e3,
            max_rate,
            max_radial,
            max_err * MHZ_PER_M_S
        );
        assert!(max_err > 8e-6 && max_err < 4e-5, "{name}: {max_err}");
        assert!((max_err - max_rate).abs() < 1e-6 && max_radial > 0.9 * max_rate);
        overall = overall.max(max_err);
    }
    eprintln!(
        "legacy_frozen_tide_rate: worst station velocity error {overall:.2e} m/s = {:.2} mHz one-way at 8.4 GHz",
        overall * MHZ_PER_M_S
    );
    assert!(overall * MHZ_PER_M_S > 0.4 && overall * MHZ_PER_M_S < 1.1);
}

/// `legacy_pole_tide` with the real polar motion (IERS C04) at the epochs of the two PRIDE
/// papers. The legacy error is split into the formula defects (latitude for co-latitude, sign of
/// m2) and the outdated mean-pole model.
#[test]
fn legacy_pole_tide_size() {
    let fx = fixture("pole_tide.json");
    let cat = StationCatalog::builtin().unwrap();
    for case in fx["cases"].as_array().unwrap().iter().take(2) {
        let tt = Epoch::<Tt>::from_mjd(f(&case["mjd_tt"]));
        let (xp, yp) = (f(&case["xp_arcsec"]) * ARCSEC, f(&case["yp_arcsec"]) * ARCSEC);
        let ((xs, ys), (xm, ym)) = (secular_pole(tt), mean_pole_2010(tt));
        eprintln!(
            "legacy_pole_tide, {}: pole ({:.0}, {:.0}) mas; secular pole ({:.0}, {:.0}), 2010 mean pole ({:.0}, {:.0}) mas",
            case["label"],
            xp / ARCSEC * 1e3,
            yp / ARCSEC * 1e3,
            xs / ARCSEC * 1e3,
            ys / ARCSEC * 1e3,
            xm / ARCSEC * 1e3,
            ym / ARCSEC * 1e3
        );
        let (mut worst, mut worst_formula, mut worst_pole): (f64, f64, f64) = (0.0, 0.0, 0.0);
        for name in [
            "ONSALA60", "WETTZELL", "MEDICINA", "YEBES40M", "METSAHOV", "SVETLOE", "ZELENCHK", "BADARY", "HARTRAO",
            "SESHAN25", "HOBART26", "NWNORCIA",
        ] {
            let r = cat.get(name).unwrap().itrs_position(tt).unwrap();
            let correct = pole_tide(r, xp, yp, tt);
            let legacy = pole_tide_legacy(r, xp, yp, tt);
            // the IERS formulas fed with the 2010 mean pole: isolates the mean-pole change
            let old_pole = pole_tide(r, xp - (xm - xs), yp - (ym - ys), tt);
            let (total, formula, pole) =
                ((legacy - correct).norm(), (legacy - old_pole).norm(), (old_pole - correct).norm());
            eprintln!(
                "  {name:9}: pole tide {:5.2} mm; legacy error {:5.2} mm = {:4.1} ps (formula {:5.2} mm, mean pole {:4.2} mm)",
                correct.norm() * 1e3,
                total * 1e3,
                total / C * 1e12,
                formula * 1e3,
                pole * 1e3
            );
            worst = worst.max(total);
            worst_formula = worst_formula.max(formula);
            worst_pole = worst_pole.max(pole);
        }
        // mm-level: several mm from the formula, <= 2 mm from the mean pole at these epochs
        assert!(worst > 2e-3 && worst < 15e-3, "{worst}");
        assert!(worst_formula > 2e-3 && worst_pole < 2.5e-3 && worst_pole > 1e-4);
    }
    // through the Site: the switch changes the pole-tide displacement only
    let (eop, eph) = real_day();
    let st = cat.get("SESHAN25").unwrap().clone();
    let base = DisplacementOptions { ocean_loading: false, ..Default::default() };
    let good = Site::new(st.clone(), eop.clone(), eph.clone(), base).unwrap();
    let bad = Site::new(st, eop, eph, DisplacementOptions { legacy_pole_tide: true, ..base }).unwrap();
    let tt = Epoch::<Tt>::from_ymd(2013, 12, 29, 21_600.0);
    let (g, b) = (good.displacements(tt).unwrap(), bad.displacements(tt).unwrap());
    assert_eq!(g.solid_tide, b.solid_tide);
    assert!((g.pole_tide.pos - b.pole_tide.pos).norm() > 5e-4);
}

/// `legacy_otl_en_swap` with the TPXO7.2 coefficients pypride used, on the GR035 day: pypride put
/// the north displacement in the east slot and vice versa. Rms and maximum of the horizontal
/// error vector over 24 h per station.
#[test]
fn legacy_otl_en_swap_size() {
    let cat = catalogue();
    let (eop, eph) = real_day();
    let base = DisplacementOptions { solid_tide: false, pole_tide: false, ..Default::default() };
    let mut overall: f64 = 0.0;
    for name in [
        "ONSALA60", "EFLSBERG", "MEDICINA", "WSTRBORK", "YEBES40M", "DSS63", "SESHAN25", "HOBART26", "HARTRAO",
        "NWNORCIA", "BADARY",
    ] {
        let st = cat.get(name).unwrap().clone();
        let good = Site::new(st.clone(), eop.clone(), eph.clone(), base).unwrap();
        let bad =
            Site::new(st, eop.clone(), eph.clone(), DisplacementOptions { legacy_otl_en_swap: true, ..base }).unwrap();
        let (mut sum2, mut max, mut max_v, mut max_up): (f64, f64, f64, f64) = (0.0, 0.0, 0.0, 0.0);
        let n = 288;
        for k in 0..n {
            let tt = Epoch::<Tt>::from_ymd(2013, 12, 29, 300.0 * k as f64);
            let (g, b) = (good.displacements(tt).unwrap().ocean_loading, bad.displacements(tt).unwrap().ocean_loading);
            let err = b.pos - g.pos;
            // the vertical component is untouched, the error is purely horizontal
            assert!(err.dot(good.enu().row(2)).abs() < 1e-15);
            sum2 += err.norm2();
            max = max.max(err.norm());
            max_v = max_v.max((b.vel - g.vel).norm());
            max_up = max_up.max(g.pos.dot(good.enu().row(2)).abs());
        }
        let rms = (sum2 / n as f64).sqrt();
        eprintln!(
            "legacy_otl_en_swap {name:9}: vertical loading up to {:5.1} mm; horizontal error rms {:5.2} mm, max {:5.2} mm = {:4.1} ps; \
             rate error up to {:.1e} m/s = {:.3} mHz",
            max_up * 1e3,
            rms * 1e3,
            max * 1e3,
            max / C * 1e12,
            max_v,
            max_v * MHZ_PER_M_S
        );
        overall = overall.max(max);
        assert!(max > 5e-4 && max < 2e-2, "{name}: {max}");
    }
    assert!(overall > 4e-3);
}

/// A station name that only a mock would know still works: `Site` takes any `Station`.
#[test]
fn custom_station() {
    let (eop, eph) = (mock_spin(), Arc::new(Circular));
    let solution = doppio_station::Solution {
        pos: Vec3::new(4_000_000.0, 1_000_000.0, 4_800_000.0),
        vel: Vec3::ZERO,
        epoch: Epoch::from_ymd(2020, 1, 1, 0.0),
        valid_from: None,
        valid_until: None,
    };
    let st = Station::new("MOBILE", solution, "hand survey");
    let options = DisplacementOptions { ocean_loading: false, ..Default::default() };
    let site = Site::new(st, eop, eph, options).unwrap();
    assert!(site.geodetic().lat > 0.8 && site.station().mount.is_none());
    assert!(site.station().axis_offset_delay(site.geodetic().lat, 0.0, 1.0).is_err()); // unknown mount: no silent zero
    assert!(site.gcrs_state(Epoch::from_ymd(2013, 12, 29, 100.0)).is_ok());
}
