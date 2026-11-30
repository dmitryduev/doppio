//! Models against independent oracles (pyerfa, astropy, mpmath, scipy; generators in
//! tools/oracle/station_*.py, outputs in tests/fixtures).

mod common;

use common::{f, fixture, vec3};
use doppio_core::constants::{ARCSEC, C, DEG, MAS};
use doppio_core::{Epoch, Tt};
use doppio_station::antenna::{axis_offset_delay, axis_offset_projection, thermal_delay};
use doppio_station::geodesy::{Geodetic, az_el_itrs, enu_basis, geodetic_from_itrs, itrs_from_geodetic};
use doppio_station::pole_tide::pole_tide;
use doppio_station::{Mount, SourceCatalog, StationCatalog};

/// ITRS <-> geodetic on GRS80, 51 points including both poles, the equator, GNSS altitude and a
/// point 1000 km deep, against
/// (a) 40-digit mpmath values (verified by the exact forward transformation), all points:
///     1e-14 rad in latitude (6e-8 m), 3e-9 m in height (3 ulp of the 6.4e6 m radius);
/// (b) ERFA gc2gd/gd2gc for the points within 50 km of the ellipsoid, same tolerances and 4e-9 m
///     for the Cartesian vector (round-off of three 6.4e6 m components). ERFA's
///     single Halley iteration is itself only good to 4e-5 m at GNSS altitude and 9e-6 m at
///     1000 km depth, so those two points are compared with (a) only.
#[test]
fn geodetic_vs_erfa() {
    let fx = fixture("geodesy.json");
    let (mut dlat, mut dh, mut dxyz, mut elat, mut eh): (f64, f64, f64, f64, f64) = (0.0, 0.0, 0.0, 0.0, 0.0);
    let mut near = 0;
    for c in fx["gc2gd"].as_array().unwrap() {
        let xyz = vec3(&c["xyz"]);
        let g = geodetic_from_itrs(xyz);
        // at the poles the longitude is arbitrary (ERFA returns 0 as well)
        assert!((g.lon - f(&c["lon"])).abs() < 1e-15, "lon {xyz:?}");
        elat = elat.max((g.lat - f(&c["exact_lat"])).abs());
        eh = eh.max((g.height - f(&c["exact_height"])).abs());
        if f(&c["height"]).abs() < 50e3 {
            near += 1;
            dlat = dlat.max((g.lat - f(&c["lat"])).abs());
            dh = dh.max((g.height - f(&c["height"])).abs());
            let back = itrs_from_geodetic(Geodetic { lon: f(&c["lon"]), lat: f(&c["lat"]), height: f(&c["height"]) });
            dxyz = dxyz.max((back - xyz).norm());
        }
    }
    eprintln!("geodetic vs mpmath (51 points): dlat {elat:.1e} rad, dh {eh:.1e} m");
    eprintln!("geodetic vs ERFA ({near} points): dlat {dlat:.1e} rad, dh {dh:.1e} m, gd2gc {dxyz:.1e} m");
    assert!(elat < 1e-14 && eh < 3e-9);
    assert!(near >= 45 && dlat < 1e-14 && dh < 3e-9 && dxyz < 4e-9);
}

/// Azimuth/elevation of ITRS directions against ERFA's spherical trigonometry (hd2ae), 40
/// random directions at 5 stations: 1e-13 rad (round-off of two different formulations).
#[test]
fn az_el_vs_erfa() {
    let fx = fixture("geodesy.json");
    let mut worst: f64 = 0.0;
    for c in fx["azel"].as_array().unwrap() {
        let g = geodetic_from_itrs(vec3(&c["xyz"]));
        let (az, el) = az_el_itrs(enu_basis(g.lon, g.lat), vec3(&c["dir_itrs"]));
        let daz = (az - f(&c["az"]) + std::f64::consts::PI).rem_euclid(std::f64::consts::TAU) - std::f64::consts::PI;
        worst = worst.max(daz.abs() * el.cos()).max((el - f(&c["el"])).abs());
    }
    eprintln!("az/el vs ERFA: max {worst:.1e} rad");
    assert!(worst < 1e-13);
}

/// The embedded ICRF3 against astropy's reading of the raw file: 155 sources (every 40th and
/// all 42 with -1 deg < Dec < 0). 1e-14 rad: both parse the same decimal strings; the last ulp of
/// the sexagesimal sum may differ.
#[test]
fn icrf3_vs_astropy() {
    let fx = fixture("sources.json");
    let cat = SourceCatalog::icrf3().unwrap();
    assert_eq!(cat.sources().len() as u64, fx["n_sources"].as_u64().unwrap());
    assert_eq!(cat.sources().iter().filter(|s| s.defining).count() as u64, fx["n_defining"].as_u64().unwrap());
    let mut worst: f64 = 0.0;
    for s in fx["sources"].as_array().unwrap() {
        let got = cat.get(s["iers"].as_str().unwrap()).unwrap();
        assert_eq!(got.name, s["icrf"].as_str().unwrap());
        assert_eq!(cat.get(&format!("ICRF {}", got.name)).unwrap().iers, got.iers);
        assert_eq!(got.defining, s["defining"].as_bool().unwrap());
        worst = worst.max((got.ra - f(&s["ra"])).abs()).max((got.dec - f(&s["dec"])).abs());
    }
    eprintln!("ICRF3 vs astropy: max {worst:.1e} rad");
    assert!(worst < 1e-14);
}

/// Galactic aberration 2015.0 -> 2027.0 against the classical (mu_alpha*, mu_delta) component
/// formulas with astropy's Galactic-centre direction. The two differ by the second-order term of
/// moving along a great circle versus linearly in (alpha, delta): (70 uas)^2 tan(dec) ~ 1e-19 rad
/// away from the poles; the Galactic-centre constants agree to 1e-5 deg (1e-17 rad). What remains
/// is f64 round-off of angles up to 2 pi: tolerance 5e-15 rad (1e-6 uas).
#[test]
fn galactic_aberration_vs_components() {
    let fx = fixture("sources.json");
    let cat = SourceCatalog::icrf3().unwrap();
    let t0 = cat.epoch.unwrap();
    let t1: Epoch<Tt> = t0 + f(&fx["ga_years"]) * 365.25 * 86_400.0;
    let (mut worst, mut biggest): (f64, f64) = (0.0, 0.0);
    for s in fx["galactic_aberration"].as_array().unwrap() {
        let src = cat.get(s["iers"].as_str().unwrap()).unwrap();
        let d = src.direction_at(t1, t0);
        worst = worst.max((d - vec3(&s["dir"])).norm());
        let shift = (d - src.direction()).norm() / MAS * 1e3;
        assert!((shift - f(&s["shift_uas"])).abs() < 1e-3, "{shift} uas");
        biggest = biggest.max(shift);
    }
    eprintln!("galactic aberration: max deviation {worst:.1e} rad; largest shift {biggest:.1} uas");
    assert!(worst < 5e-15);
}

/// Pole tide (IERS 2018 closed formulas) against the displacement derived numerically from the
/// centrifugal-potential perturbation (mpmath). The IERS coefficients 33 and 9 mm/arcsec are
/// roundings of 33.27 and 8.96, so the tolerance is 1.5 % of the displacement + 1e-6 m; any error
/// of sign, co-latitude or m2 convention changes the result by ~100 %. Seven stations, real polar
/// motion at the epochs of the two PRIDE papers, 2026 and a synthetic spot case.
#[test]
fn pole_tide_vs_potential() {
    let fx = fixture("pole_tide.json");
    let mut worst: f64 = 0.0;
    for case in fx["cases"].as_array().unwrap() {
        let tt = Epoch::<Tt>::from_mjd(f(&case["mjd_tt"]));
        let (xp, yp) = (f(&case["xp_arcsec"]) * ARCSEC, f(&case["yp_arcsec"]) * ARCSEC);
        for (name, want) in case["stations"].as_object().unwrap() {
            let r = vec3(&fx["positions"][name]);
            let (got, want) = (pole_tide(r, xp, yp, tt), vec3(want));
            let rel = (got - want).norm() / want.norm();
            worst = worst.max(rel);
            assert!((got - want).norm() < 0.015 * want.norm() + 1e-6, "{name} {}: {got:?} vs {want:?}", case["label"]);
        }
    }
    eprintln!("pole tide vs potential: max relative deviation {:.2} %", worst * 100.0);
}

fn mount(s: &str) -> Mount {
    match s {
        "MO_AZEL" => Mount::AzEl,
        "MO_EQUA" => Mount::Equatorial,
        "MO_XYNO" => Mount::XyNorth,
        "MO_XYEA" => Mount::XyEast,
        "MO_RICH" => Mount::Richmond,
        _ => panic!("{s}"),
    }
}

/// Axis-offset and thermal-deformation delays of nine real antennas (all five mount types) from
/// the embedded catalogue against the per-mount closed formulas evaluated in Python from the raw
/// antenna-info file. Tolerances: 1e-13 on the projection factor (two formulations of the same
/// spherical triangle), 1e-21 s on the delays (1e-10 relative of a 20 ns / 30 ps term).
#[test]
fn antenna_terms_vs_closed_forms() {
    let fx = fixture("antenna.json");
    let cat = StationCatalog::builtin().unwrap();
    let (mut dproj, mut dao, mut dth): (f64, f64, f64) = (0.0, 0.0, 0.0);
    for c in fx["cases"].as_array().unwrap() {
        let st = cat.get(c["station"].as_str().unwrap()).unwrap();
        let (lat, az, el) = (f(&c["lat"]), f(&c["az"]), f(&c["el"]));
        let m = mount(c["mount"].as_str().unwrap());
        assert_eq!(st.mount, Some(m), "{}", st.name);
        assert_eq!(st.axis_offset, Some(f(&c["axis_offset"])));
        dproj = dproj.max((axis_offset_projection(m, lat, az, el) - f(&c["projection"])).abs());
        dao = dao.max((st.axis_offset_delay(lat, az, el).unwrap() - f(&c["axis_offset_delay"])).abs());
        assert_eq!(
            st.axis_offset_delay(lat, az, el).unwrap(),
            axis_offset_delay(m, st.axis_offset.unwrap(), lat, az, el)
        );
        let th = st.thermal_delay(lat, az, el, f(&c["temp_antenna_k"]), f(&c["temp_foundation_k"])).unwrap();
        dth = dth.max((th - f(&c["thermal_delay"])).abs());
    }
    eprintln!("antenna: projection {dproj:.1e}, axis offset {dao:.1e} s, thermal {dth:.1e} s");
    assert!(dproj < 1e-13 && dao < 1e-21 && dth < 1e-21);
}

/// Gravitational deformation against scipy's cubic spline through the raw IVS table.
/// Tolerance 0.01 ps: 4-point Lagrange versus a global spline on 1-degree nodes (the table is
/// designed for < 0.25 ps interpolation error; natural and not-a-knot splines differ by 0.001 ps).
#[test]
fn gravity_deformation_vs_scipy() {
    let fx = fixture("antenna.json");
    let cat = StationCatalog::builtin().unwrap();
    let now = Epoch::<Tt>::from_ymd(2020, 1, 1, 0.0);
    let mut worst: f64 = 0.0;
    for g in fx["gravity"].as_array().unwrap() {
        let st = cat.get(g["station"].as_str().unwrap()).unwrap();
        let got = st.gravity_delay(f(&g["el_deg"]) * DEG, now).unwrap().expect("model");
        worst = worst.max((got - f(&g["delay_s"])).abs());
    }
    eprintln!("gravitational deformation vs scipy: max {:.4} ps", worst * 1e12);
    assert!(worst < 0.01e-12);
    // Effelsberg: the largest known effect, -92 mm of path near the horizon
    let ef = cat.get("EFLSBERG").unwrap();
    let d = ef.gravity_delay(5.0 * DEG, now).unwrap().unwrap();
    assert!((d * C + 0.0917).abs() < 1e-3, "{} mm", d * C * 1e3);
    // the Yebes model starts on 2011-11-11; stations without a model report None
    let ys = cat.get("YEBES40M").unwrap();
    assert!(ys.gravity_delay(0.5, Epoch::from_ymd(2010, 1, 1, 0.0)).unwrap().is_none());
    assert!(ys.gravity_delay(0.5, now).unwrap().is_some());
    assert!(cat.get("HARTRAO").unwrap().gravity_delay(0.5, now).unwrap().is_none());
    assert!(ef.gravity_delay(-0.1, now).is_err());
}

/// `legacy_thermal_sign`: pypride added the thermal term with the wrong sign, i.e. an error of
/// twice the effect. Effelsberg, structure 15 K above its reference temperature.
#[test]
fn legacy_thermal_sign_size() {
    let cat = StationCatalog::builtin().unwrap();
    let ef = cat.get("EFLSBERG").unwrap();
    let th = ef.thermal.unwrap();
    let lat = ef.geodetic(Epoch::from_ymd(2013, 12, 29, 0.0)).unwrap().lat;
    let t = th.t_ref + 15.0;
    let mut worst: f64 = 0.0;
    for el_deg in [10.0, 30.0, 60.0, 85.0] {
        let args = (&th, ef.mount.unwrap(), ef.axis_offset.unwrap(), lat, 1.0, el_deg * DEG, t, t);
        let good = thermal_delay(args.0, args.1, args.2, args.3, args.4, args.5, args.6, args.7, false);
        let bad = thermal_delay(args.0, args.1, args.2, args.3, args.4, args.5, args.6, args.7, true);
        assert_eq!(bad, -good);
        eprintln!(
            "thermal Effelsberg dT=15 K, el {el_deg:2}: {:+.2} mm; legacy error {:+.2} mm = {:.1} ps",
            good * C * 1e3,
            (bad - good) * C * 1e3,
            (bad - good) * 1e12
        );
        worst = worst.max((bad - good).abs());
    }
    // a warm antenna is taller: the wavefront arrives earlier at high elevation
    assert!(thermal_delay(&th, Mount::AzEl, 0.0, lat, 0.0, 80.0 * DEG, t, t, false) < 0.0);
    assert!(worst * C > 5e-3 && worst * C < 12e-3, "{} mm", worst * C * 1e3);
}
