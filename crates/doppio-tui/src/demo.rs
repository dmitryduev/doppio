//! `Scene::demo()`: a synthetic but physically plausible stand-in for the real pipeline.
//!
//! The scenario is EVN experiment GR035, the Mars Express Phobos fly-by of 2013-12-28/29, tracked in three-way X-band
//! Doppler and phase-referenced VLBI by 29 telescopes. Everything is computed here from first principles with
//! deliberately simple models, good to roughly 1e-3 of each quantity: Keplerian planets (JPL approximate elements),
//! a circular Moon, a Keplerian MEX orbit tuned so that it meets Phobos at 07:09 UTC, a uniformly rotating Earth
//! without precession, nutation or polar motion, Chao-type troposphere, a single-layer diurnal ionosphere. The legacy
//! defects use the formulas and magnitudes of the audit notes. None of it is meant to be compared with real data.

use std::f64::consts::{PI, TAU};

use crate::math::*;
use crate::scene::*;

const GM_SUN: f64 = 1.327_124_400_18e20;
const GM_EARTH: f64 = 3.986_004_418e14;
const GM_MARS: f64 = 4.282_837e13;
const R_MARS: f64 = 3.3895e6;
/// Earth rotation rate [rad/s].
const OMEGA: f64 = 7.292_115e-5;
/// Obliquity of the ecliptic at J2000 [rad].
const EPS: f64 = 0.409_092_804_2;
const F_UP: f64 = 7.166e9;
const F_DL: f64 = F_UP * 880.0 / 749.0;
const STEP: f64 = 120.0;
/// 2013-12-28 17:40:00 UTC, the nominal start of GR035.
const EPOCH_UNIX: f64 = 1_388_252_400.0;
/// 24 h 50 min, to the nominal stop at 2013-12-29 18:30:00 UTC.
const SPAN: f64 = 89_400.0;
/// Phobos closest approach, 2013-12-29 07:09 UTC [s since epoch].
const T_FLYBY: f64 = 48_540.0;
const PHOBOS_A: f64 = 9.376e6;
/// Half step [s] of the finite differences that turn light times into rates.
const H: f64 = 20.0;

/// Keplerian elements at J2000 and their rates per Julian century (JPL "approximate positions of the planets",
/// 1800-2050): a [au], e, I [deg], mean longitude [deg], longitude of perihelion [deg], longitude of node [deg].
type Elements = [f64; 12];
#[rustfmt::skip]
const MERCURY: Elements = [0.38709927, 0.20563593, 7.00497902, 252.25032350, 77.45779628, 48.33076593,
    0.00000037, 0.00001906, -0.00594749, 149472.67411175, 0.16047689, -0.12534081];
#[rustfmt::skip]
const VENUS: Elements = [0.72333566, 0.00677672, 3.39467605, 181.97909950, 131.60246718, 76.67984255,
    0.00000390, -0.00004107, -0.00078890, 58517.81538729, 0.00268329, -0.27769418];
#[rustfmt::skip]
const EARTH: Elements = [1.00000261, 0.01671123, -0.00001531, 100.46457166, 102.93768193, 0.0,
    0.00000562, -0.00004392, -0.01294668, 35999.37244981, 0.32327364, 0.0];
#[rustfmt::skip]
const MARS: Elements = [1.52371034, 0.09339410, 1.84969142, -4.55343205, -23.94362959, 49.55953891,
    0.00001847, 0.00007882, -0.00813131, 19140.30268499, 0.44441088, -0.29257343];

/// (name, code, ITRF position [m]). Receiving stations and positions are those of the GR035 VEX file;
/// the three uplink stations come from the legacy `glo.sit` catalogue.
#[rustfmt::skip]
const STATIONS: [(&str, &str, V3); 32] = [
    ("CEDUNA", "Cd", [-3753443.5, 3912709.8, -3348066.8]),
    ("HOBART12", "Hb", [-3949990.7, 2522421.2, -4311708.2]),
    ("YARRA12M", "Yg", [-2388896.0, 5043350.0, -3078591.0]),
    ("KATH12M", "Ke", [-4147354.5, 4581542.4, -1573303.3]),
    ("WARK", "Ww", [-5115324.4, 477843.3, -3767192.9]),
    ("YAMAGU32", "Ym", [-3502544.3, 3950966.4, 3566381.2]),
    ("TIANMA65", "T6", [-2826708.6, 4679237.0, 3274667.6]),
    ("KUNMING", "Km", [-1281152.9, 5640864.4, 2682653.5]),
    ("KVNUS", "Ku", [-3287268.5, 4023449.2, 3687380.1]),
    ("BADARY", "Bd", [-838201.1, 3865751.6, 4987670.9]),
    ("URUMQI", "Ur", [228310.2, 4631922.8, 4367064.1]),
    ("ZELENCHK", "Zc", [3451207.5, 3060375.4, 4391915.1]),
    ("HART", "Hh", [5085442.8, 2668263.8, -2768696.7]),
    ("WETTZELL", "Wz", [4075539.6, 931735.6, 4801629.5]),
    ("SVETLOE", "Sv", [2730173.7, 1562442.8, 5529969.2]),
    ("MEDICINA", "Mc", [4461369.7, 919597.1, 4449559.4]),
    ("WSTRBORK", "Wb", [3828445.4, 445223.9, 5064921.7]),
    ("ONSALA60", "On", [3370605.8, 711917.7, 5349830.9]),
    ("YEBES40M", "Ys", [4848761.8, -261484.2, 4123085.0]),
    ("VLBA_SC", "Sc", [2607848.6, -5488069.5, 1932739.7]),
    ("VLBA_HN", "Hn", [1446374.9, -4447939.7, 4322306.2]),
    ("VLBA_NL", "Nl", [-130872.5, -4762317.1, 4226851.0]),
    ("VLBA_FD", "Fd", [-1324009.3, -5332181.9, 3231962.4]),
    ("VLBA_LA", "La", [-1449752.6, -4975298.6, 3709123.8]),
    ("VLBA_KP", "Kp", [-1995678.9, -5037317.7, 3357328.0]),
    ("VLBA_PT", "Pt", [-1640954.0, -5014816.0, 3575411.8]),
    ("VLBA_BR", "Br", [-2112065.2, -3705356.5, 4726813.7]),
    ("VLBA_OV", "Ov", [-2409150.4, -4478573.1, 3838617.3]),
    ("VLBA_MK", "Mk", [-5464075.2, -2495248.0, 2148297.4]),
    ("NWNORCIA", "Nn", [-2414067.0, 4907869.4, -3270605.4]),
    ("DSS63", "63", [4849092.6, -360180.5, 4115109.2]),
    ("DSS14", "14", [-2353621.3, -4641341.5, 3677052.3]),
];
const N_RX: usize = 29;

fn eq2ecl(v: V3) -> V3 {
    let (s, c) = EPS.sin_cos();
    [v[0], v[1] * c + v[2] * s, -v[1] * s + v[2] * c]
}
fn ecl2eq(v: V3) -> V3 {
    let (s, c) = EPS.sin_cos();
    [v[0], v[1] * c - v[2] * s, v[1] * s + v[2] * c]
}
/// Rotation about the z axis by `angle` [rad].
fn rot_z(v: V3, angle: f64) -> V3 {
    let (s, c) = angle.sin_cos();
    [v[0] * c - v[1] * s, v[0] * s + v[1] * c, v[2]]
}

/// A fixed Keplerian orbit: mean anomaly `m0 + n t` with `t` in seconds since the scene epoch. Keeping the epoch out
/// of the anomaly is what keeps the positions smooth at the 1e-4 m level (a Julian date in one f64 would not).
#[derive(Clone, Copy)]
struct Orbit {
    a: f64,
    e: f64,
    m0: f64,
    n: f64,
    /// Unit vectors toward the pericentre and 90 deg ahead of it in the orbital plane.
    p: V3,
    q: V3,
}

impl Orbit {
    fn new(a: f64, e: f64, inc: f64, node: f64, peri: f64, m0: f64, n: f64) -> Self {
        let ((sw, cw), (so, co), (si, ci)) = (peri.sin_cos(), node.sin_cos(), inc.sin_cos());
        let p = [cw * co - sw * so * ci, cw * so + sw * co * ci, sw * si];
        let q = [-sw * co - cw * so * ci, -sw * so + cw * co * ci, cw * si];
        Orbit { a, e, m0, n, p, q }
    }
    fn planet(el: &Elements, jd0: f64) -> Self {
        let t = (jd0 - 2_451_545.0) / 36_525.0;
        let v = |i: usize| el[i] + el[i + 6] * t;
        let (node, lperi) = (v(5).to_radians(), v(4).to_radians());
        let n = el[9].to_radians() / (36_525.0 * 86_400.0);
        Orbit::new(v(0) * AU, v(1), v(2).to_radians(), node, lperi - node, v(3).to_radians() - lperi, n)
    }
    /// Position for eccentric anomaly `ea` [rad].
    fn at_ea(&self, ea: f64) -> V3 {
        let (x, y) = (self.a * (ea.cos() - self.e), self.a * (1.0 - self.e * self.e).sqrt() * ea.sin());
        add(scale(self.p, x), scale(self.q, y))
    }
    fn at(&self, t: f64) -> V3 {
        let m = (self.m0 + self.n * t + PI).rem_euclid(TAU) - PI;
        let mut ea = m + self.e * m.sin();
        for _ in 0..12 {
            let step = (ea - self.e * ea.sin() - m) / (1.0 - self.e * ea.cos());
            ea -= step;
            if step.abs() < 1e-15 {
                break;
            }
        }
        self.at_ea(ea)
    }
    fn path(&self, n: usize) -> Vec<V3> {
        (0..=n).map(|k| self.at_ea(TAU * k as f64 / n as f64)).collect()
    }
}

struct Model {
    earth: Orbit,
    mars: Orbit,
    /// MEX and the moons of Mars, in the Mars equatorial frame `basis`.
    mex: Orbit,
    phobos: Orbit,
    deimos: Orbit,
    basis: [V3; 3],
    /// Earth rotation angle at the epoch [rad] and days since J2000 at the epoch.
    gmst0: f64,
    d0: f64,
}

impl Model {
    fn new() -> Self {
        let jd0 = 2_440_587.5 + EPOCH_UNIX / 86_400.0;
        let d0 = jd0 - 2_451_545.0;
        // Mars equatorial frame from the IAU pole (RA 317.681 deg, Dec 52.887 deg).
        let pole = eq2ecl(lonlat(317.681_f64.to_radians(), 52.887_f64.to_radians()));
        let x = unit(cross([0.0, 0.0, 1.0], pole));
        let basis = [x, cross(pole, x), pole];

        // MEX: 7 h period, 350 km pericentre altitude, near-polar. The argument of pericentre puts the outbound
        // crossing of Phobos' orbital radius on the line of nodes; the epoch of pericentre puts it at T_FLYBY.
        let period = 7.0 * 3600.0;
        let n = TAU / period;
        let a = (GM_MARS / (n * n)).cbrt();
        let e = 1.0 - (R_MARS + 350e3) / a;
        let nu = ((a * (1.0 - e * e) / PHOBOS_A - 1.0) / e).acos();
        let ea = 2.0 * (((1.0 - e) / (1.0 + e)).sqrt() * (nu / 2.0).tan()).atan();
        let t_peri = T_FLYBY - (ea - e * ea.sin()) / n;
        let mex = Orbit::new(a, e, 86.6_f64.to_radians(), 1.3, PI - nu, -n * t_peri, n);

        // Phobos just ahead of the crossing point at T_FLYBY: the miss distance comes out near the 58 km from the
        // centre (45 km above the surface) that was flown.
        let x = mex.at(T_FLYBY);
        let circular = |a: f64, period: f64, lon_at_flyby: f64| {
            let n = TAU / period;
            Orbit::new(a, 0.0, 0.0, 0.0, 0.0, lon_at_flyby - n * T_FLYBY, n)
        };
        Model {
            earth: Orbit::planet(&EARTH, jd0),
            mars: Orbit::planet(&MARS, jd0),
            mex,
            phobos: circular(PHOBOS_A, 27_553.8, x[1].atan2(x[0]) + 82e3 / PHOBOS_A),
            deimos: circular(2.3463e7, 109_074.8, 1.0),
            basis,
            gmst0: TAU * (0.779_057_273_264 + 1.002_737_811_911_354_5 * d0).fract(),
            d0,
        }
    }
    /// Mars-frame vector to ecliptic axes.
    fn mars_frame(&self, v: V3) -> V3 {
        add(add(scale(self.basis[0], v[0]), scale(self.basis[1], v[1])), scale(self.basis[2], v[2]))
    }
    /// Heliocentric spacecraft position.
    fn sc(&self, t: f64) -> V3 {
        add(self.mars.at(t), self.mars_frame(self.mex.at(t)))
    }
    fn gmst(&self, t: f64) -> f64 {
        self.gmst0 + OMEGA * t
    }
    /// Geocentric station position in ecliptic axes.
    fn site(&self, xyz: V3, t: f64) -> V3 {
        eq2ecl(rot_z(xyz, self.gmst(t)))
    }
    /// Geocentric Moon: circular, inclined 5.145 deg, good to a few degrees.
    fn moon(&self, t: f64) -> V3 {
        let d = self.d0 + t / 86_400.0;
        let lon = (218.316 + 13.176_396 * d).to_radians();
        let lat = 5.145_f64.to_radians() * (lon - (125.04 - 0.052_953_9 * d).to_radians()).sin();
        scale(lonlat(lon, lat), 3.844e8)
    }
    /// Down-leg light time [s] and heliocentric spacecraft position at emission, for reception at `rx` at time `t`.
    fn down(&self, rx: V3, t: f64) -> (f64, V3) {
        let mut tau = 700.0;
        let mut sc = self.sc(t - tau);
        for _ in 0..4 {
            tau = norm(sub(sc, rx)) / C;
            sc = self.sc(t - tau);
        }
        (tau, sc)
    }
    /// Three-way light time [s] for reception at station `rx` at time `t`, transmitted by station `tx`.
    fn three_way(&self, rx: V3, tx: V3, t: f64) -> f64 {
        let (down, sc) = self.down(add(self.earth.at(t), self.site(rx, t)), t);
        let mut up = down;
        for _ in 0..4 {
            let tt = t - down - up;
            up = norm(sub(sc, add(self.earth.at(tt), self.site(tx, tt)))) / C;
        }
        down + up
    }
}

/// Central-difference time derivative of a series (one-sided at the ends).
fn ddt(s: &[f64], i: usize) -> f64 {
    let (lo, hi) = (i.saturating_sub(1), (i + 1).min(s.len() - 1));
    (s[hi] - s[lo]) / ((hi - lo).max(1) as f64 * STEP)
}

/// Relativistic (Shapiro) light-time term of the Sun [s] for a leg between heliocentric points `a` and `b`.
fn shapiro(a: V3, b: V3) -> f64 {
    let (r1, r2, r12) = (norm(a), norm(b), norm(sub(a, b)));
    2.0 * GM_SUN / C.powi(3) * ((r1 + r2 + r12) / (r1 + r2 - r12)).ln()
}

/// Per-station geometry and media on the time grid.
struct Site {
    xyz: V3,
    lat: f64,
    lon: f64,
    height: f64,
    min_el: f64,
    /// Fractional frequency offset of the station clock.
    clock: f64,
    az: Vec<f64>,
    el: Vec<f64>,
    /// Geocentric position, ecliptic axes [m].
    pos: Vec<V3>,
    /// Heliocentric velocity [m/s].
    vel: Vec<V3>,
    /// Tropospheric delay [s], ionospheric group delay at the downlink and uplink frequencies [s].
    trop: Vec<f64>,
    iono_dl: Vec<f64>,
    iono_ul: Vec<f64>,
    /// Shapiro delay of the station-spacecraft leg [s].
    rlt: Vec<f64>,
    /// (U + v^2/2) / c^2: fractional rate of the station clock against coordinate time.
    rate: Vec<f64>,
}

impl Scene {
    /// The synthetic GR035 scene (see the module documentation of `demo.rs`).
    pub fn demo() -> Scene {
        let m = Model::new();
        let n = (SPAN / STEP) as usize + 1;
        let ts: Vec<f64> = (0..n).map(|i| i as f64 * STEP).collect();

        // --- geocentric series -------------------------------------------------------------------------------
        let geo = |t: f64| m.down(m.earth.at(t), t);
        let earth: Vec<V3> = ts.iter().map(|&t| m.earth.at(t)).collect();
        let v_earth: Vec<V3> = ts.iter().map(|&t| scale(sub(m.earth.at(t + 1.0), m.earth.at(t - 1.0)), 0.5)).collect();
        let (mut light_time, mut sc_ret, mut khat) = (vec![], vec![], vec![]);
        let (mut range, mut range_rate, mut ra, mut dec, mut occulted) = (vec![], vec![], vec![], vec![], vec![]);
        let (mut sub_lon, mut sub_lat, mut sun_lon, mut sun_lat, mut gmst) = (vec![], vec![], vec![], vec![], vec![]);
        let wrap = |a: f64| (a + PI).rem_euclid(TAU) - PI;
        for (i, &t) in ts.iter().enumerate() {
            let (tau, sc) = geo(t);
            let r = sub(sc, earth[i]);
            let req = ecl2eq(r);
            let g = m.gmst(t);
            light_time.push(tau);
            sc_ret.push(sc);
            khat.push(unit(r));
            range.push(norm(r));
            range_rate.push((geo(t + H).0 - geo(t - H).0) * C / (2.0 * H));
            ra.push(req[1].atan2(req[0]).rem_euclid(TAU));
            dec.push((req[2] / norm(req)).asin());
            sub_lon.push(wrap(req[1].atan2(req[0]) - g));
            sub_lat.push((req[2] / norm(req)).asin());
            let sun = ecl2eq(scale(earth[i], -1.0));
            sun_lon.push(wrap(sun[1].atan2(sun[0]) - g));
            sun_lat.push((sun[2] / norm(sun)).asin());
            gmst.push(g);
            // Occultation by Mars as seen from the geocentre.
            let q = m.mars_frame(m.mex.at(t - tau));
            let los = unit(sub(m.mars.at(t - tau), earth[i]));
            let along = dot(q, los);
            occulted.push(along > 0.0 && norm(sub(q, scale(los, along))) < R_MARS);
        }

        // --- stations ----------------------------------------------------------------------------------------
        let omega = eq2ecl([0.0, 0.0, OMEGA]);
        let sites: Vec<Site> = STATIONS
            .iter()
            .enumerate()
            .map(|(j, &(_, _, xyz))| {
                let (lat, lon, height) = geodetic(xyz);
                let (up, east) = (lonlat(lon, lat), [-lon.sin(), lon.cos(), 0.0]);
                let north = cross(up, east);
                let ztd = (2.30 * (-height / 8500.0).exp() + 0.25 * lat.cos().powi(2)) / C;
                let mut s = Site {
                    xyz,
                    lat,
                    lon,
                    height,
                    min_el: if j < N_RX { 10_f64 } else { 7_f64 }.to_radians(),
                    clock: ((j * 7919 % 97) as f64 / 97.0 - 0.5) * 8e-13,
                    az: Vec::with_capacity(n),
                    el: Vec::with_capacity(n),
                    pos: Vec::with_capacity(n),
                    vel: Vec::with_capacity(n),
                    trop: Vec::with_capacity(n),
                    iono_dl: Vec::with_capacity(n),
                    iono_ul: Vec::with_capacity(n),
                    rlt: Vec::with_capacity(n),
                    rate: Vec::with_capacity(n),
                };
                for (i, &t) in ts.iter().enumerate() {
                    let p = m.site(xyz, t);
                    // Topocentric direction in the Earth-fixed frame.
                    let d = rot_z(ecl2eq(sub(sub(sc_ret[i], earth[i]), p)), -gmst[i]);
                    let el = (dot(d, up) / norm(d)).asin();
                    s.az.push(dot(d, east).atan2(dot(d, north)).rem_euclid(TAU));
                    s.el.push(el);
                    // Media, evaluated no lower than 3 deg so that the series stay finite below the horizon.
                    let e = el.max(3_f64.to_radians());
                    s.trop.push(ztd / (e.sin() + 0.00143 / (e.tan() + 0.0445)));
                    let local = lon - sun_lon[i] - 30_f64.to_radians(); // TEC peaks at 14 h local time
                    let vtec = (6.0 + 34.0 * local.cos().max(0.0).powf(1.5)) * (0.4 + 0.6 * lat.cos().powi(2));
                    let slant = vtec / (1.0 - (6.371e6 * e.cos() / 6.821e6).powi(2)).sqrt();
                    s.iono_dl.push(40.3e16 * slant / (C * F_DL * F_DL));
                    s.iono_ul.push(40.3e16 * slant / (C * F_UP * F_UP));
                    let helio = add(earth[i], p);
                    let v = add(v_earth[i], cross(omega, p));
                    s.rlt.push(shapiro(helio, sc_ret[i]));
                    s.rate.push((GM_SUN / norm(helio) + GM_EARTH / norm(p) + 0.5 * dot(v, v)) / (C * C));
                    s.pos.push(p);
                    s.vel.push(v);
                }
                s
            })
            .collect();

        // --- uplink timeline: stay on a station while it is above 20 deg, else take the highest one ------------
        let mut uplink: Vec<UplinkSegment> = vec![];
        let best = |i: usize| (N_RX..sites.len()).max_by(|&a, &b| sites[a].el[i].total_cmp(&sites[b].el[i])).unwrap();
        let mut cur = best(0);
        let mut start = -1800.0;
        for (i, &t) in ts.iter().enumerate() {
            if sites[cur].el[i] < 20_f64.to_radians() && best(i) != cur {
                uplink.push(UplinkSegment { station: cur, t_start: start, t_stop: t, freq: F_UP, rate: 0.0 });
                (cur, start) = (best(i), t);
            }
        }
        uplink.push(UplinkSegment { station: cur, t_start: start, t_stop: SPAN + STEP, freq: F_UP, rate: 0.0 });
        // Transmitting station for the signal received at sample i.
        let tx_of: Vec<usize> = (0..n)
            .map(|i| {
                let t = ts[i] - 2.0 * light_time[i];
                uplink.iter().find(|u| t < u.t_stop).map_or(cur, |u| u.station)
            })
            .collect();

        // --- Doppler -----------------------------------------------------------------------------------------
        let station_series: Vec<StationSeries> = sites
            .iter()
            .map(|s| {
                const NAMES: [&str; 5] = ["geometric", "relativistic", "troposphere", "ionosphere", "clock"];
                let mut terms = Vec::from(NAMES.map(|name| Term { name, y: Vec::with_capacity(n) }));
                for (i, &t) in ts.iter().enumerate() {
                    let x = &sites[tx_of[i]];
                    let l_dot = (m.three_way(s.xyz, x.xyz, t + H) - m.three_way(s.xyz, x.xyz, t - H)) / (2.0 * H);
                    let values = [
                        -F_DL * l_dot,
                        F_DL * (s.rate[i] - x.rate[i] - ddt(&s.rlt, i) - ddt(&x.rlt, i)),
                        -F_DL * (ddt(&s.trop, i) + ddt(&x.trop, i)),
                        F_DL * (ddt(&s.iono_dl, i) + ddt(&x.iono_ul, i)),
                        F_DL * (x.clock - s.clock),
                    ];
                    terms.iter_mut().zip(values).for_each(|(term, v)| term.y.push(v));
                }
                let doppler = (0..n).map(|i| terms.iter().map(|term| term.y[i]).sum()).collect();
                let visible: Vec<bool> = (0..n).map(|i| s.el[i] > s.min_el && !occulted[i]).collect();
                StationSeries {
                    az: s.az.clone(),
                    el: s.el.clone(),
                    scheduled: visible.clone(),
                    on_target: visible.clone(),
                    visible,
                    doppler,
                    terms,
                    tx: tx_of.iter().map(|&j| Some(j)).collect(),
                }
            })
            .collect();

        // --- baselines ---------------------------------------------------------------------------------------
        let mut baselines = Vec::with_capacity(N_RX * (N_RX - 1) / 2);
        for a in 0..N_RX {
            for b in a + 1..N_RX {
                let (sa, sb) = (&sites[a], &sites[b]);
                let mut bl = Baseline {
                    a,
                    b,
                    delay: Vec::with_capacity(n),
                    terms: DelayTerms::default(),
                    u: Vec::with_capacity(n),
                    v: Vec::with_capacity(n),
                    w: Vec::with_capacity(n),
                };
                for i in 0..n {
                    let (pa, pb, k) = (sa.pos[i], sb.pos[i], khat[i]);
                    let r = sub(sc_ret[i], earth[i]);
                    let d = sub(pb, pa);
                    // Exact difference of the two ranges, written so that nothing of order `range` cancels.
                    let exact = dot(scale(d, -1.0), sub(scale(r, 2.0), add(pa, pb)))
                        / (norm(sub(r, pa)) + norm(sub(r, pb)))
                        / C;
                    let plane = -dot(k, d) / C;
                    // Station b keeps moving while the wavefront travels from a to b.
                    let retard = 1.0 / (1.0 + dot(k, sb.vel[i]) / C);
                    let (xa, xb) = (add(earth[i], pa), add(earth[i], pb));
                    let grav = 2.0 * GM_SUN / C.powi(3) * ((norm(xa) + dot(k, xa)) / (norm(xb) + dot(k, xb))).ln()
                        + earth_shapiro(sa.el[i], sb.el[i]);
                    let terms = [
                        plane * retard,
                        grav,
                        sb.trop[i] - sa.trop[i],
                        sa.iono_dl[i] - sb.iono_dl[i],
                        (exact - plane) * retard,
                    ];
                    bl.terms.geometric.push(terms[0]);
                    bl.terms.gravitational.push(terms[1]);
                    bl.terms.troposphere.push(terms[2]);
                    bl.terms.ionosphere.push(terms[3]);
                    bl.terms.curvature.push(terms[4]);
                    bl.delay.push(terms.iter().sum());
                    let (deq, keq) = (ecl2eq(d), ecl2eq(k));
                    let east = unit([-keq[1], keq[0], 0.0]);
                    bl.u.push(dot(deq, east));
                    bl.v.push(dot(deq, cross(keq, east)));
                    bl.w.push(dot(deq, keq));
                }
                baselines.push(bl);
            }
        }

        // --- bodies ------------------------------------------------------------------------------------------
        let jd0 = 2_451_545.0 + m.d0;
        let mars: Vec<V3> = ts.iter().map(|&t| m.mars.at(t)).collect();
        let planet = |name: &str, radius: f64, o: Orbit| Body {
            name: name.into(),
            kind: BodyKind::Planet,
            parent: Some(0),
            radius,
            pos: ts.iter().map(|&t| o.at(t)).collect(),
            orbit: o.path(180),
        };
        let mars_moon = |name: &str, radius: f64, o: Orbit| Body {
            name: name.into(),
            kind: BodyKind::Moon,
            parent: Some(5),
            radius,
            pos: ts.iter().zip(&mars).map(|(&t, &c)| add(c, m.mars_frame(o.at(t)))).collect(),
            orbit: o.path(120).into_iter().map(|p| m.mars_frame(p)).collect(),
        };
        let bodies = vec![
            Body {
                name: "Sun".into(),
                kind: BodyKind::Star,
                parent: None,
                radius: 6.957e8,
                pos: vec![[0.0; 3]; n],
                orbit: vec![],
            },
            planet("Mercury", 2.4397e6, Orbit::planet(&MERCURY, jd0)),
            planet("Venus", 6.0518e6, Orbit::planet(&VENUS, jd0)),
            planet("Earth", 6.371e6, m.earth),
            Body {
                name: "Moon".into(),
                kind: BodyKind::Moon,
                parent: Some(3),
                radius: 1.7374e6,
                pos: ts.iter().zip(&earth).map(|(&t, &e)| add(e, m.moon(t))).collect(),
                orbit: (0..=120).map(|k| m.moon(k as f64 / 120.0 * 27.321_66 * 86_400.0)).collect(),
            },
            planet("Mars", R_MARS, m.mars),
            mars_moon("Phobos", 1.1267e4, m.phobos),
            mars_moon("Deimos", 6.2e3, m.deimos),
        ];
        let pos_centric: Vec<V3> = ts.iter().map(|&t| m.mars_frame(m.mex.at(t))).collect();
        let target = Target {
            name: "Mars Express".into(),
            code: "MEX".into(),
            center: 5,
            pos: pos_centric.iter().zip(&mars).map(|(&p, &c)| add(c, p)).collect(),
            pos_centric,
            orbit: m.mex.path(240).into_iter().map(|p| m.mars_frame(p)).collect(),
            range,
            range_rate,
            light_time,
            ra,
            dec,
            sub_lon,
            sub_lat,
            occulted,
        };

        // --- event log ---------------------------------------------------------------------------------------
        let name = |j: usize| STATIONS[j].0;
        let mut events = vec![Event {
            t: 0.0,
            kind: EventKind::Info,
            text: format!("GR035 starts: three-way X band, uplink from {}", name(uplink[0].station)),
        }];
        for (j, s) in sites.iter().enumerate().take(N_RX) {
            for i in 1..n {
                let up = s.el[i] > s.min_el;
                if up != (s.el[i - 1] > s.min_el) {
                    let (kind, what) = if up { (EventKind::Aos, "AOS") } else { (EventKind::Los, "LOS") };
                    let text = format!("{what} {} ({}), az {:.0}°", STATIONS[j].1, name(j), s.az[i].to_degrees());
                    events.push(Event { t: i as f64 * STEP, kind, text });
                }
            }
        }
        for w in uplink.windows(2) {
            let text = format!("uplink {} → {}", name(w[0].station), name(w[1].station));
            events.push(Event { t: w[1].t_start, kind: EventKind::Uplink, text });
        }
        let period = TAU / m.mex.n;
        let t_peri = -m.mex.m0 / m.mex.n;
        for k in -8..8 {
            let t = t_peri + k as f64 * period;
            if (0.0..SPAN).contains(&t) {
                let alt = (norm(m.mex.at(t)) - R_MARS) / 1e3;
                events.push(Event {
                    t,
                    kind: EventKind::Geometry,
                    text: format!("pericentre, {alt:.0} km above Mars"),
                });
            }
        }
        let miss = |t: f64| norm(sub(m.mex.at(t), m.phobos.at(t)));
        let t_ca = (-600..600).map(|k| T_FLYBY + k as f64).min_by(|a, b| miss(*a).total_cmp(&miss(*b))).unwrap();
        events.push(Event {
            t: t_ca,
            kind: EventKind::Key,
            text: format!("PHOBOS FLY-BY, {:.0} km from its centre", miss(t_ca) / 1e3),
        });
        for i in 1..n {
            if target.occulted[i] != target.occulted[i - 1] {
                let text = if target.occulted[i] { "MEX goes behind Mars" } else { "MEX out of occultation" };
                events.push(Event { t: i as f64 * STEP, kind: EventKind::Geometry, text: text.into() });
            }
        }
        events.push(Event { t: SPAN, kind: EventKind::Info, text: "GR035 ends".into() });
        events.sort_by(|a, b| a.t.total_cmp(&b.t));

        // --- legacy defects: legacy minus correct, per receiving station against the geocentre -----------------
        let rate = |delay: &[f64]| -> Vec<f64> { (0..n).map(|i| -F_DL * ddt(delay, i)).collect() };
        let per_station = |f: &dyn Fn(usize, usize) -> f64| -> Vec<Vec<f64>> {
            (0..N_RX).map(|j| (0..n).map(|i| f(j, i)).collect()).collect()
        };
        let defect =
            |id: &str, name: &str, location: &str, description: &str, delay: Vec<Vec<f64>>, doppler: Vec<Vec<f64>>| {
                let moves = |rows: &[Vec<f64>]| rows.iter().flatten().any(|x| *x != 0.0);
                let affects = match (moves(&delay), moves(&doppler)) {
                    (true, true) => "delay, Doppler",
                    (true, false) => "delay",
                    _ => "Doppler",
                };
                LegacyDefect {
                    id: id.into(),
                    name: name.into(),
                    location: location.into(),
                    description: description.into(),
                    affects: affects.into(),
                    measured: Measured::Done(Change { delay, doppler }),
                }
            };
        let delay_only = |f: &dyn Fn(usize, usize) -> f64| {
            let delay = per_station(f);
            let doppler = delay.iter().map(|d| rate(d)).collect();
            (delay, doppler)
        };
        let zeros = || vec![vec![0.0; n]; N_RX];
        let mas = |x: f64| x / MAS;
        // The Sun's gravitational delay of the station against the geocentre.
        let (sun_grav, sun_grav_rate) = delay_only(&|j, i| {
            let (xg, xj) = (earth[i], add(earth[i], sites[j].pos[i]));
            2.0 * GM_SUN / C.powi(3) * ((norm(xg) + dot(khat[i], xg)) / (norm(xj) + dot(khat[i], xj))).ln()
        });
        let (simultaneity, simultaneity_rate) = delay_only(&|j, i| {
            let p = sites[j].pos[i];
            -dot(v_earth[i], p) * dot(khat[i], cross(omega, p)) / C.powi(3)
        });
        let earth_grav = per_station(&|j, i| 2.0 * GM_EARTH / C.powi(3) * (1.0 + sites[j].el[i].max(0.0).sin()).ln());
        let quantised = per_station(&|j, i| {
            // ULP of the time of day in seconds: the legacy delay is a difference of two such numbers.
            let tod = (EPOCH_UNIX + ts[i]).rem_euclid(86_400.0).max(1.0);
            let q = 2_f64.powi(tod.log2().floor() as i32 - 52);
            let delay = -dot(khat[i], sites[j].pos[i]) / C;
            (delay / q).round() * q - delay
        });
        let iono_sign = per_station(&|j, i| 2.0 * sites[j].iono_dl[i]);
        let iono_sign_rate = per_station(&|j, i| -2.0 * station_series[j].terms[3].y[i]);
        // The published size of the DE405 - DE440 direction difference (docs/verification, see the Papers screen).
        let de405 = crate::papers_data::GR035_DE405;
        let (ephemeris, ephemeris_rate) = delay_only(&|j, i| {
            let (peq, keq) = (ecl2eq(sites[j].pos[i]), ecl2eq(khat[i]));
            let east = unit([-keq[1], keq[0], 0.0]);
            -(dot(peq, east) * mas(de405[0]) + dot(peq, cross(keq, east)) * mas(de405[1])) / C
        });
        let shapiro_rate = per_station(&|j, i| {
            let leg = |j: usize| {
                let helio = add(earth[i], sites[j].pos[i]);
                let (r0, r1, r01) = (norm(helio), norm(sc_ret[i]), norm(sub(sc_ret[i], helio)));
                8.0 * GM_SUN * GM_SUN / C.powi(5) * r01 / ((r0 + r1).powi(2) - r01 * r01)
            };
            F_DL * (leg(j) + leg(tx_of[i]))
        });
        let p2 = |j: usize| {
            let s = (sites[j].xyz[2] / norm(sites[j].xyz)).powi(2);
            -7.55e-13 * (1.5 * s - 0.5)
        };
        let j2 = per_station(&|j, i| F_DL * (p2(tx_of[i]) - p2(j)));
        let v_scale = per_station(&|j, i| -9.9e-9 * F_DL * dot(khat[i], cross(omega, sites[j].pos[i])) / C);
        let defects = vec![
            defect(
                "double-shapiro",
                "Shapiro delay counted twice",
                "vintlib.py:16923 delay_nf_moyer",
                "The near-field light-time solution already contains the gravitational delay of every body; the \
                 legacy code then adds T_g on top. A diurnal signature of several hundred ps on a \
                 geocentre-station baseline.",
                sun_grav,
                sun_grav_rate,
            ),
            defect(
                "no-simultaneity",
                "Baseline simultaneity",
                "vintlib.py:16622 R_2_t_1",
                "Station 2 is taken at the GCRS-simultaneous instead of the BCRS-simultaneous epoch. The missing term \
                 -(V_E.b)(K.w2)/c^3 is a constant plus a semi-diurnal wave of a few ps.",
                simultaneity,
                simultaneity_rate,
            ),
            defect(
                "earth-shapiro",
                "Earth's gravity term dropped",
                "vintlib.py:15809 delay_iers",
                "With GEOCENTR as reference the far-field model silently omits the Earth's own Shapiro term while the \
                 near-field model keeps it. Elevation dependent: it looks like a small mapping-function error.",
                earth_grav,
                zeros(),
            ),
            defect(
                "f64-delay",
                "Delay quantised by float64",
                "vintlib.py:16656 t_1 = t_1_days*86400",
                "The delay is formed as the difference of two absolute epochs of ~5e4 s held in f64, so it lands on a \
                 grid whose step doubles at every power of two of the time of day. Noise rather than bias.",
                quantised,
                zeros(),
            ),
            defect(
                "iono-group-sign-for-phase",
                "Ionosphere: group-delay sign",
                "vintlib.py:15551 ion_igs",
                "The carrier phase is advanced by the ionosphere. A positive model delay therefore doubles the \
                 ionospheric phase instead of removing it. Doppler: twice the ionospheric rate.",
                iono_sign,
                iono_sign_rate,
            ),
            defect(
                "ephemeris-de405",
                "DE405 a priori ephemeris",
                "classes.py:812 constants, pleph",
                "ESOC orbits of the era were tied to DE405. Against DE440 the geocentric direction of Mars on \
                 2013-12-29 differs by a fraction of a mas (the measured value is on the Papers screen).",
                ephemeris,
                ephemeris_rate,
            ),
            defect(
                "shapiro-rate-bracket",
                "Shapiro-rate bracket",
                "vintlib.py:17320 doppler_bc",
                "In dRLT/dt the term 2GM/c^2, a length, is added to a speed. The result is a spurious, always \
                 positive frequency bias, the same at every station, growing toward superior conjunction.",
                zeros(),
                shapiro_rate,
            ),
            defect(
                "point-mass-earth-clock",
                "Station clocks without J2",
                "vintlib.py:17318 doppler_bc",
                "The Earth enters the station proper-time rate as a point mass; the oblateness term \
                 -7.55e-13 P2(sin lat) is missing. Constant per transmitter-receiver pair, with steps at uplink \
                 hand-overs. Exactly zero for true two-way.",
                zeros(),
                j2,
            ),
            defect(
                "receiver-velocity",
                "Receiver velocity scale",
                "vintlib.py:17172 doppler_bc",
                "L_C is divided by c^2 and a vector is squared element-wise, so the receiver's barycentric velocity \
                 is scaled by -9.9e-9 while the transmitter's is not. A diurnal sinusoid, zero at transit.",
                zeros(),
                v_scale,
            ),
        ];

        let row = |kind: &str, name: &str, detail: &str| DataRow {
            kind: kind.into(),
            name: name.into(),
            detail: detail.into(),
            more: String::new(),
            bytes: 0,
            status: DataStatus::Demo,
        };
        Scene {
            meta: Meta {
                experiment: "GR035".into(),
                description: "Mars Express Phobos fly-by".into(),
                source: "synthetic demo".into(),
                synthetic: true,
                doppler_mode: "3-way".into(),
                band: "X".into(),
                uplink_freq: F_UP,
                downlink_freq: F_DL,
                turnaround: (880, 749),
                subband: (8.412e9, 16e6),
                notes: vec![
                    "every number of this scene is synthetic: simple self-contained models, not the pipeline. \
                             Run `crema <VEX>` for the real thing."
                        .into(),
                ],
            },
            time: TimeGrid { epoch_unix: EPOCH_UNIX, step: STEP, n },
            bodies,
            target,
            earth: EarthSeries { sun_lon, sun_lat },
            stations: STATIONS
                .iter()
                .zip(&sites)
                .enumerate()
                .map(|(j, (&(name, code, xyz), s))| Station {
                    name: name.into(),
                    code: code.into(),
                    origin: if j < N_RX { "GR035 VEX file" } else { "pypride glo.sit" }.into(),
                    xyz,
                    lat: s.lat,
                    lon: s.lon,
                    height: s.height,
                    min_el: s.min_el,
                    uplink_only: j >= N_RX,
                })
                .collect(),
            station_series,
            baselines,
            uplink,
            events,
            scans: vec![],
            defects,
            coarse: 1,
            data: vec![
                row("orbits", "Keplerian planets", "JPL approximate elements, 1800-2050"),
                row("orbits", "Keplerian Mars Express", "7 h period, tuned to meet Phobos at 07:09 UTC"),
                row("orbits", "circular Moon, Phobos, Deimos", "fixed planes"),
                row("Earth", "uniform rotation", "no precession, nutation or polar motion"),
                row("stations", "GR035 VEX positions", "29 telescopes and 3 uplink stations"),
                row("troposphere", "Chao-type mapping", "zenith delay from height and latitude"),
                row("ionosphere", "single layer, diurnal", "TEC peaks at 14 h local time"),
                row("uplink", "highest station above 20 deg", "constant carrier"),
                row("defects", "formulas of the audit notes", "nine of the registry's 33"),
            ],
        }
    }
}

/// The Earth's own Shapiro term on a baseline [s] from the two elevations [rad] (IERS 2010 eq. 11.5).
fn earth_shapiro(el_a: f64, el_b: f64) -> f64 {
    2.0 * GM_EARTH / C.powi(3) * ((1.0 + el_a.max(0.0).sin()) / (1.0 + el_b.max(0.0).sin())).ln()
}

/// Geodetic latitude [rad], east longitude [rad] and height [m] on the GRS80 ellipsoid (Bowring).
fn geodetic(p: V3) -> (f64, f64, f64) {
    let (a, f) = (6_378_137.0, 1.0 / 298.257_222_101);
    let (b, e2) = (a * (1.0 - f), f * (2.0 - f));
    let rho = p[0].hypot(p[1]);
    let th = (p[2] * a).atan2(rho * b);
    let lat = (p[2] + e2 / (1.0 - e2) * b * th.sin().powi(3)).atan2(rho - e2 * a * th.cos().powi(3));
    let nu = a / (1.0 - e2 * lat.sin().powi(2)).sqrt();
    (lat, p[1].atan2(p[0]), rho / lat.cos() - nu)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The demo must stay physically plausible: these are the numbers the screens quote.
    #[test]
    fn demo_is_plausible() {
        let s = Scene::demo();
        let n = s.time.n;
        assert_eq!(n, 746);
        assert_eq!(s.n_rx(), 29);
        assert_eq!(s.baselines.len(), 406);
        // Mars was 1.39 au away and MEX one-way light time about 11.6 min.
        let au = s.target.range[n / 2] / AU;
        assert!((1.36..1.42).contains(&au), "range {au} au");
        assert!((670.0..720.0).contains(&s.target.light_time[0]));
        // Mars was in Virgo, a few degrees south of the equator.
        assert!((185.0..200.0).contains(&s.target.ra[0].to_degrees()), "ra {}", s.target.ra[0].to_degrees());
        assert!((-8.0..0.0).contains(&s.target.dec[0].to_degrees()), "dec {}", s.target.dec[0].to_degrees());
        // Wettzell: 49.14 N, 12.88 E, 669 m.
        let wz = s.stations.iter().find(|x| x.code == "Wz").unwrap();
        assert!((wz.lat.to_degrees() - 49.145).abs() < 0.01 && (wz.lon.to_degrees() - 12.877).abs() < 0.01);
        assert!((wz.height - 669.0).abs() < 5.0, "height {}", wz.height);
        // The schedule opens on the Australian and Asian stations.
        let cd = s.stations.iter().position(|x| x.code == "Cd").unwrap();
        assert!(s.station_series[cd].visible[0]);
        // Doppler: dominated by the geometric term, |shift| below 1 MHz; other terms are tiny but not zero.
        for st in s.station_series.iter().take(29) {
            let max = |v: &[f64]| v.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
            assert!((1e5..2e6).contains(&max(&st.terms[0].y)), "geometric {}", max(&st.terms[0].y));
            assert!(max(&st.terms[1].y) < 20.0 && max(&st.terms[4].y) < 0.1);
            assert!(st.doppler.iter().all(|x| x.is_finite()));
        }
        // Delays: bounded by the Earth's diameter; curvature of a 1.4 au wavefront is hundreds of ns at most.
        for b in &s.baselines {
            assert!(b.delay.iter().all(|x| x.abs() < 0.0426));
            assert!(b.terms.curvature.iter().all(|x| x.abs() < 400e-9));
            let (u, v, w) = (b.u[10], b.v[10], b.w[10]);
            assert!(((u * u + v * v + w * w).sqrt() / C - b.delay[10].abs()) > -1e-6);
        }
        // The Sun stands over Greenwich at noon UTC (to the equation of time) near the southern tropic; Mars is in
        // the morning sky, 87 deg west of it; both sub-points drift west at the Earth's rotation rate.
        let noon = s.time.nearest(18.0 * 3600.0 + 20.0 * 60.0);
        let west = |lon: &[f64], i: usize| (lon[i] - lon[i + 30]).rem_euclid(TAU).to_degrees();
        assert!(s.earth.sun_lon[noon].to_degrees().abs() < 1.5, "sun at {}", s.earth.sun_lon[noon].to_degrees());
        assert!((s.earth.sun_lat[noon].to_degrees() + 23.2).abs() < 0.3);
        assert!(
            (west(&s.earth.sun_lon, noon) - 15.0).abs() < 0.1 && (west(&s.target.sub_lon, noon) - 15.0).abs() < 0.1
        );
        let elongation = (s.earth.sun_lon[noon] - s.target.sub_lon[noon]).rem_euclid(TAU).to_degrees();
        assert!((elongation - 87.0).abs() < 3.0, "elongation {elongation}");
        // The fly-by happens where and when it should.
        let flyby = s.events.iter().find(|e| e.text.contains("FLY-BY")).unwrap();
        assert!((flyby.t - T_FLYBY).abs() < 120.0, "fly-by at {}", flyby.t);
        assert!(s.uplink.len() >= 3 && s.uplink.windows(2).all(|w| w[0].t_stop == w[1].t_start));
        assert_eq!(s.defects.len(), 9);
        for d in &s.defects {
            let Measured::Done(change) = &d.measured else { panic!("{} is not measured", d.id) };
            assert!(change.delay.len() == 29 && change.doppler.len() == 29);
            assert!(change.delay.iter().chain(&change.doppler).all(|row| row.len() == n));
        }
        // The Sun's differential gravitational delay is of the size the registry quotes for the real geometry.
        let Measured::Done(double) = &s.defects[0].measured else { unreachable!() };
        let peak = double.delay.iter().flatten().fold(0.0_f64, |m, x| m.max(x.abs()));
        assert!((2e-10..7e-10).contains(&peak), "double Shapiro peak {peak} s");
    }
}
