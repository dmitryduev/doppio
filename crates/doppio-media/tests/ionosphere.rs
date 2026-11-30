//! Ionosphere against an independent Python implementation written from the IONEX specification
//! (`tools/oracle/media_ionex.py`, fixture `ionex.json`) on two real CODE maps, analytic checks on
//! synthetic maps, and the quantified effect of every legacy switch.

mod common;

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use common::{close, close_rel, data, fixture, num};
use doppio_core::{Epoch, Error, Utc};
use doppio_media::ionosphere::{IonoMapping, IonoOptions, iono_delay, pierce_point, slant_tec};
use doppio_media::{AzEl, Geodetic, Ionex, Observable, TECU};
use serde_json::Value;

const Z_2013: &str = "CODG3620.13I.Z";
const GZ_2026: &str = "COD0OPSFIN_20263000000_01D_01H_GIM.INX.gz";

/// Required agreement with the oracle is 0.01 TECU. Both sides evaluate the same piecewise-linear
/// model in f64, differing only in the order of operations and in degrees vs radians, so the
/// achievable (and asserted) agreement is ~1e-9 TECU; for slant TEC the pierce point comes from two
/// different formulations (vector intersection vs spherical trigonometry), still good to 1e-8 TECU.
const VTEC_TOL: f64 = 1e-9;
const STEC_TOL: f64 = 1e-8;

fn at(ionex: &Ionex, t: f64) -> Epoch<Utc> {
    let e = ionex.epochs[0];
    Epoch::new(e.day(), e.sec() + t)
}

fn site(c: &Value) -> Geodetic {
    Geodetic { lat: num(c, "lat"), lon: num(c, "lon"), height: num(c, "h") }
}

#[test]
fn real_files_parse() {
    let f = fixture("ionex");
    for name in [Z_2013, GZ_2026] {
        let x = Ionex::from_bytes(&data(name)).unwrap();
        let o = &f["files"][name];
        assert_eq!(x.epochs.len() as f64, num(o, "n_maps"));
        assert_eq!((x.nlat as f64, x.nlon as f64), (num(o, "nlat"), num(o, "nlon")));
        assert_eq!((x.base_radius, x.height), (num(o, "base_radius_m"), num(o, "height_m")));
        assert_eq!(x.mapping_function, "NONE");
        let e: Vec<f64> = o["first_epoch"].as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect();
        assert_eq!(x.epochs[0], Epoch::from_ymd(e[0] as i32, e[1] as u32, e[2] as u32, e[3]));
        assert_eq!(x.epochs[1].sec() - x.epochs[0].sec(), num(o, "interval_s"));
        assert_eq!(x.epochs.last().unwrap().day(), x.epochs[0].day() + 1);
        assert_eq!(num(o, "n_missing"), 0.0);
        // grid: 87.5 .. -87.5 by -2.5 deg, -180 .. 180 by 5 deg
        close(x.lat0.to_degrees(), 87.5, 1e-12, "lat0");
        close(x.dlat.to_degrees(), -2.5, 1e-12, "dlat");
        close(x.lon0.to_degrees(), -180.0, 1e-12, "lon0");
        close(x.dlon.to_degrees(), 5.0, 1e-12, "dlon");
        // every value of every map: the sum over all nodes of all maps equals the oracle's
        let mut sum = 0.0;
        let mut max: f64 = 0.0;
        for &t in &x.epochs {
            for j in 0..x.nlat {
                for i in 0..x.nlon {
                    let v = x.vtec(x.lat0 + j as f64 * x.dlat, x.lon0 + i as f64 * x.dlon, t).unwrap() / TECU;
                    sum += v;
                    max = max.max(v);
                }
            }
        }
        close_rel(sum, num(o, "sum_tecu"), 1e-12, "sum of all map values");
        close(max, num(o, "max_tecu"), 1e-9, "peak TEC");
    }
    // the header comment of the 2013 file lists the peak TEC of the first map as 84.7 TECU
    let x = Ionex::from_bytes(&data(Z_2013)).unwrap();
    let t0 = x.epochs[0];
    let peak = (0..x.nlat * x.nlon)
        .map(|k| x.vtec(x.lat0 + (k / x.nlon) as f64 * x.dlat, x.lon0 + (k % x.nlon) as f64 * x.dlon, t0).unwrap())
        .fold(0.0, f64::max);
    close(peak / TECU, 84.7, 1e-9, "peak of the first map");
}

#[test]
fn vtec_matches_independent_implementation() {
    let f = fixture("ionex");
    let mut worst: f64 = 0.0;
    for name in [Z_2013, GZ_2026] {
        let x = Ionex::from_bytes(&data(name)).unwrap();
        let cases = f["files"][name]["vtec"].as_array().unwrap();
        assert_eq!(cases.len(), 60);
        for c in cases {
            let v = x.vtec(num(c, "lat"), num(c, "lon"), at(&x, num(c, "t"))).unwrap() / TECU;
            close(v, num(c, "vtec"), VTEC_TOL, "VTEC");
            worst = worst.max((v - num(c, "vtec")).abs());
        }
    }
    eprintln!("VTEC vs oracle (120 points, 2 files): worst difference {worst:.1e} TECU");
}

#[test]
fn slant_tec_matches_independent_implementation() {
    let f = fixture("ionex");
    let (mut worst, mut worst_ipp): (f64, f64) = (0.0, 0.0);
    for name in [Z_2013, GZ_2026] {
        let x = Ionex::from_bytes(&data(name)).unwrap();
        let cases = f["files"][name]["stec"].as_array().unwrap();
        assert_eq!(cases.len(), 60);
        for c in cases {
            let dir = AzEl::new(num(c, "az"), num(c, "el"));
            let s = slant_tec(&x, &site(c), &dir, at(&x, num(c, "t")), &IonoOptions::default()).unwrap();
            // pierce point from vector geometry vs spherical trigonometry: 1e-11 rad = 0.07 mm on the shell
            let dlon = (s.pierce.lon - num(c, "ipp_lon") + PI).rem_euclid(TAU) - PI;
            close(s.pierce.lat, num(c, "ipp_lat"), 1e-11, "pierce latitude");
            close(dlon, 0.0, 1e-11, "pierce longitude");
            assert!((-PI..PI).contains(&s.pierce.lon));
            close_rel(s.pierce.mapping, num(c, "mapping"), 1e-12, "mapping function");
            close(s.vtec / TECU, num(c, "vtec"), STEC_TOL, "VTEC at the pierce point");
            close(s.stec / TECU, num(c, "stec"), STEC_TOL, "STEC");
            worst = worst.max((s.stec / TECU - num(c, "stec")).abs());
            worst_ipp = worst_ipp.max((s.pierce.lat - num(c, "ipp_lat")).abs()).max(dlon.abs());
            // CODE's modified single-layer mapping: same pierce point and VTEC, smaller slant factor
            let m = slant_tec(
                &x,
                &site(c),
                &dir,
                at(&x, num(c, "t")),
                &IonoOptions { mapping: IonoMapping::Modified, ..Default::default() },
            )
            .unwrap();
            assert_eq!((m.vtec, m.pierce.lat, m.pierce.lon), (s.vtec, s.pierce.lat, s.pierce.lon));
            close_rel(m.pierce.mapping, num(c, "mapping_mslm"), 1e-13, "modified mapping function");
            close(m.stec / TECU, num(c, "stec_mslm"), STEC_TOL, "STEC, modified mapping");
            assert!(m.stec <= s.stec * (1.0 + 1e-3));
        }
    }
    eprintln!(
        "STEC vs oracle (120 rays, 2 files): worst difference {worst:.1e} TECU, pierce point {worst_ipp:.1e} rad"
    );
}

#[test]
fn stec_rate_matches_differenced_oracle() {
    // Oracle: +-30 s difference of the independent implementation along the track of a source at
    // the position of Mars. The model derivative here uses +-1 s; the two differ by the curvature of
    // STEC(t) over a minute and by kinks of the piecewise-linear model inside the 60 s window:
    // 3 % of the rate plus 2e-5 TECU/s (0.003 mHz of X-band Doppler) covers both.
    let f = fixture("ionex");
    let x = Ionex::from_bytes(&data(Z_2013)).unwrap();
    let cases = f["rates"].as_array().unwrap();
    assert_eq!(cases.len(), 48);
    let mut rms = 0.0;
    for c in cases {
        let dir = AzEl { az: num(c, "az"), el: num(c, "el"), az_rate: num(c, "az_rate"), el_rate: num(c, "el_rate") };
        let s = slant_tec(&x, &site(c), &dir, at(&x, num(c, "t")), &IonoOptions::default()).unwrap();
        close(s.stec / TECU, num(c, "stec"), STEC_TOL, "STEC");
        let want = num(c, "stec_rate");
        close(s.stec_rate / TECU, want, 0.03 * want.abs() + 2e-5, "STEC rate");
        rms += (iono_delay(s.stec_rate, 8.4e9, Observable::Phase, &IonoOptions::default()) * 8.4e9).powi(2);
    }
    // carrier-phase Doppler shift -f d(tau_phase)/dt at 8.4 GHz on the GR035 day
    let rms = (rms / cases.len() as f64).sqrt();
    eprintln!("ionospheric X-band Doppler on 2013-12-28 (8 stations, el > 12 deg): {:.3} mHz rms", rms * 1e3);
    assert!(rms > 0.1e-3 && rms < 1.5e-3);
}

/// A synthetic global IONEX file: 2.5 x 5 deg grid, 13 two-hourly maps, values in 0.1 TECU from
/// `f(lat_deg, lon_deg, hours)` [TECU].
fn synthetic(f: impl Fn(f64, f64, f64) -> f64) -> Ionex {
    let h = |data: &str, label: &str| format!("{data:<60}{label}\n");
    let mut s = String::new();
    s += &h("     1.1            IONOSPHERE MAPS     MIX", "IONEX VERSION / TYPE");
    s += &h("  6371.0", "BASE RADIUS");
    s += &h("     2", "MAP DIMENSION");
    s += &h("   450.0 450.0   0.0", "HGT1 / HGT2 / DHGT");
    s += &h("    87.5 -87.5  -2.5", "LAT1 / LAT2 / DLAT");
    s += &h("  -180.0 180.0   5.0", "LON1 / LON2 / DLON");
    s += &h("    -1", "EXPONENT");
    s += &h("", "END OF HEADER");
    for k in 0..13 {
        s += &h(&format!("{:6}", k + 1), "START OF TEC MAP");
        s += &h(&format!("  2020     3    20{:6}     0     0", 2 * k), "EPOCH OF CURRENT MAP");
        for j in 0..71 {
            let lat = 87.5 - 2.5 * j as f64;
            s += &h(&format!("  {lat:6.1}-180.0 180.0   5.0 450.0"), "LAT/LON1/LON2/DLON/H");
            for i in 0..73 {
                s += &format!("{:5}", (10.0 * f(lat, -180.0 + 5.0 * i as f64, 2.0 * k as f64)).round() as i32);
                if i % 16 == 15 || i == 72 {
                    s += "\n";
                }
            }
        }
        s += &h(&format!("{:6}", k + 1), "END OF TEC MAP");
    }
    s += &h("", "END OF FILE");
    Ionex::parse(&s).unwrap()
}

#[test]
fn analytic_zenith_and_uniform_shell() {
    // uniform 25 TECU shell: STEC = 25 TECU x mapping, the same in every azimuth up to the
    // 0.19 deg tilt of the geodetic vertical; at the equator and the pole exactly so
    let x = synthetic(|_, _, _| 25.0);
    let t = Epoch::<Utc>::from_ymd(2020, 3, 20, 30_000.0);
    let opts = IonoOptions::default();
    let eq = Geodetic { lat: 0.0, lon: 1.0, height: 0.0 };
    let r = eq.ecef().norm();
    for el_deg in [5.0f64, 20.0, 45.0, 90.0] {
        let el = el_deg.to_radians();
        let textbook = 1.0 / (r / 6821e3 * el.cos()).asin().cos(); // sin z' = r/(R+H) sin z
        for az in [0.0, 1.0, FRAC_PI_2, 4.0] {
            let s = slant_tec(&x, &eq, &AzEl::new(az, el), t, &opts).unwrap();
            close_rel(s.stec, 25.0 * TECU * textbook, 1e-12, "uniform shell");
            // zero up to the round-off of differencing 2.5e17 electrons/m^2 over 2 s (1e-13 TECU/s)
            close(s.stec_rate, 0.0, 1e3, "uniform shell rate");
        }
    }
    // zenith: STEC == VTEC of the map right above the station (real map, equatorial station, where
    // the ellipsoid normal is radial)
    let real = Ionex::from_bytes(&data(Z_2013)).unwrap();
    let t = Epoch::<Utc>::from_ymd(2013, 12, 28, 45_000.0);
    for lon_deg in [-150.0f64, -64.5, 0.0, 27.7, 116.2, 179.9] {
        let st = Geodetic { lat: 0.0, lon: lon_deg.to_radians(), height: 300.0 };
        let s = slant_tec(&real, &st, &AzEl::new(0.3, FRAC_PI_2), t, &opts).unwrap();
        close_rel(s.stec, real.vtec(0.0, st.lon, t).unwrap(), 1e-12, "zenith STEC = VTEC");
        close_rel(s.pierce.mapping, 1.0, 1e-14, "zenith mapping");
    }
    // mid-latitude zenith: the geodetic vertical is tilted by <= 0.19 deg from the radial, which moves
    // the pierce point by <= 1.5 km: still the VTEC above the station to 1e-3 TECU-level
    let st = Geodetic { lat: 0.9, lon: 0.2, height: 0.0 };
    let s = slant_tec(&real, &st, &AzEl::new(0.0, FRAC_PI_2), t, &opts).unwrap();
    let (_, lat_gc) = st.ecef().to_lon_lat();
    close(s.stec / TECU, real.vtec(lat_gc, st.lon, t).unwrap() / TECU, 5e-3, "mid-latitude zenith");
}

#[test]
fn analytic_symmetries() {
    let opts = IonoOptions::default();
    let t = Epoch::<Utc>::from_ymd(2020, 3, 20, 33_333.0);
    // zonal map (a function of latitude only): mirror-image rays east and west of the meridian see
    // the same TEC, the hemispheres mirror each other, and the Sun-fixed rotation changes nothing
    let zonal = synthetic(|lat, _, _| 10.0 + 40.0 * (1.0 - (lat / 90.0).abs()));
    for (lat, lon) in [(0.6f64, -1.9f64), (-0.6, 2.4), (0.2, 3.1)] {
        let (n, s) = (Geodetic { lat, lon, height: 0.0 }, Geodetic { lat: -lat, lon, height: 0.0 });
        for (az, el) in [(0.7, 0.25), (2.0, 0.6), (1.3, 1.2)] {
            let e = slant_tec(&zonal, &n, &AzEl::new(az, el), t, &opts).unwrap();
            let w = slant_tec(&zonal, &n, &AzEl::new(TAU - az, el), t, &opts).unwrap();
            let m = slant_tec(&zonal, &s, &AzEl::new(PI - az, el), t, &opts).unwrap();
            let fixed =
                slant_tec(&zonal, &n, &AzEl::new(az, el), t, &IonoOptions { legacy_no_map_rotation: true, ..opts })
                    .unwrap();
            close_rel(w.stec, e.stec, 1e-12, "east/west mirror");
            close_rel(m.stec, e.stec, 1e-12, "north/south mirror");
            close_rel(fixed.stec, e.stec, 1e-12, "rotation irrelevant for a zonal map");
        }
    }
    // a pattern that is frozen in local time, TEC = g(lon + 15 deg/h * UT), piecewise linear with
    // knots on the grid (a 360 deg triangle wave): the Sun-fixed interpolation is then exact at any
    // epoch between maps, while interpolating at fixed geographic longitude is not
    let g = |x: f64| 20.0 + 30.0 * (1.0 - ((x.rem_euclid(360.0) - 180.0) / 180.0).abs());
    let frozen = synthetic(|_, lon, hours| g(lon + 15.0 * hours));
    let mut worst_fixed: f64 = 0.0;
    // (12 deg, 11.2 h) sits on the crest of the wave, between the maps of 10 h and 12 h
    for (lon_deg, sod) in [(-171.3f64, 1234.0), (12.0, 30_000.0), (12.0, 40_320.0), (97.7, 50_500.0), (179.0, 82_000.0)]
    {
        let t = Epoch::<Utc>::from_ymd(2020, 3, 20, sod);
        let v = frozen.vtec(0.3, lon_deg.to_radians(), t).unwrap() / TECU;
        // 0.05 TECU: the file stores 0.1 TECU integers
        close(v, g(lon_deg + 15.0 * sod / 3600.0), 0.05 + 1e-9, "Sun-fixed pattern");
        let st = Geodetic { lat: 0.0, lon: lon_deg.to_radians(), height: 0.0 };
        let fixed = slant_tec(
            &frozen,
            &st,
            &AzEl::new(0.0, FRAC_PI_2),
            t,
            &IonoOptions { legacy_no_map_rotation: true, ..opts },
        )
        .unwrap();
        worst_fixed = worst_fixed.max((fixed.stec / TECU - g(lon_deg + 15.0 * sod / 3600.0)).abs());
    }
    // without the rotation the crest is flattened: 0.4 * 47 + 0.6 * 48 = 47.6 instead of 50 TECU
    close(worst_fixed, 2.4, 0.06, "no-rotation error at the crest");
}

#[test]
fn errors_are_loud() {
    let x = Ionex::from_bytes(&data(Z_2013)).unwrap();
    let st = Geodetic { lat: 0.7, lon: 0.2, height: 0.0 };
    let opts = IonoOptions::default();
    let inside = Epoch::<Utc>::from_ymd(2013, 12, 28, 100.0);
    assert!(slant_tec(&x, &st, &AzEl::new(1.0, 0.5), inside, &opts).is_ok());
    for t in [Epoch::<Utc>::from_ymd(2013, 12, 27, 86_399.0), Epoch::from_ymd(2013, 12, 29, 1.0)] {
        assert!(matches!(slant_tec(&x, &st, &AzEl::new(1.0, 0.5), t, &opts), Err(Error::OutOfRange { .. })));
    }
    assert!(slant_tec(&x, &st, &AzEl::new(1.0, 0.0), inside, &opts).is_err());
    assert!(pierce_point(&Geodetic { lat: 0.0, lon: 0.0, height: 500e3 }, 0.0, 1.0, 6821e3).is_err());
    assert!(Ionex::from_bytes(b"\x1f\x8bnot really gzip").is_err());
    // the first and last second still have a (one-sided) rate
    let s = slant_tec(&x, &st, &AzEl::new(1.0, 0.5), x.epochs[0], &opts).unwrap();
    assert!(s.stec_rate.is_finite());
}

/// rms and max of a slice.
fn rms_max(d: &[f64]) -> (f64, f64) {
    ((d.iter().map(|x| x * x).sum::<f64>() / d.len() as f64).sqrt(), d.iter().fold(0.0, |m, x| m.max(x.abs())))
}

#[test]
fn legacy_switches_reproduce_and_quantify() {
    // Tracks: a source at the position of Mars on the GR035 day (2013-12-28), sampled every 10 min
    // above 10 deg, CODE map. The oracle carries the correct STEC, the STEC without map rotation and
    // an emulation of legacy `ion_igs` as coded (bilinear instead of the legacy bicubic spline).
    let f = fixture("ionex");
    let x = Ionex::from_bytes(&data(Z_2013)).unwrap();
    let good = IonoOptions::default();
    let no_rot = IonoOptions { legacy_no_map_rotation: true, ..good };
    let pierce_only = IonoOptions { legacy_pierce_point: true, ..good };
    let legacy = IonoOptions { legacy_pierce_point: true, legacy_no_map_rotation: true, ..good };
    let k_x = iono_delay(TECU, 8.4e9, Observable::Group, &good); // s per TECU at 8.4 GHz
    close_rel(k_x, 1.9055e-11, 1e-4, "1 TECU at X band");

    eprintln!("legacy switches on the GR035 day (STEC error, TECU; X-band group delay error, ps):");
    for tr in f["tracks"].as_array().unwrap() {
        let name = tr["station"].as_str().unwrap();
        let st = site(tr);
        let (mut d_pierce, mut d_rot) = (Vec::new(), Vec::new());
        for row in tr["rows"].as_array().unwrap() {
            let r: Vec<f64> = row.as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect();
            let (t, dir) = (at(&x, r[0]), AzEl::new(r[1], r[2]));
            let stec = |o: &IonoOptions| slant_tec(&x, &st, &dir, t, o).unwrap().stec / TECU;
            // each mode reproduces the corresponding oracle column
            close(stec(&good), r[3], STEC_TOL, "track STEC");
            close(stec(&no_rot), r[4], STEC_TOL, "track STEC without rotation");
            close(stec(&legacy), r[5], STEC_TOL, "track STEC, legacy emulation");
            d_pierce.push(stec(&pierce_only) - stec(&good));
            d_rot.push(stec(&no_rot) - stec(&good));
        }
        let ((p_rms, p_max), (r_rms, r_max)) = (rms_max(&d_pierce), rms_max(&d_rot));
        eprintln!(
            "  {name:9} legacy_pierce_point: rms {p_rms:5.2} max {p_max:5.2} TECU = {:6.1} / {:6.1} ps | legacy_no_map_rotation: rms {r_rms:4.2} max {r_max:4.2} TECU = {:5.1} / {:5.1} ps",
            p_rms * k_x * 1e12,
            p_max * k_x * 1e12,
            r_rms * k_x * 1e12,
            r_max * k_x * 1e12
        );
        // the sizes this test pins down (TECU rms of slant TEC)
        let band = match name {
            // west longitudes: read at the 180 deg meridian instead of their own
            "YEBES40M" | "DSS14" => 10.0..20.0,
            "SC-VLBA" => 25.0..40.0,
            // southern hemisphere, east longitudes: longitude offset of the pierce point mirrored
            "HARTRAO" => 4.0..9.0,
            "HOBART26" | "NWNORCIA" => 1.0..5.0,
            // northern mid-latitudes at east longitudes: nearly right
            _ => 0.0..1.5,
        };
        assert!(band.contains(&p_rms), "{name}: legacy pierce point rms {p_rms} TECU not in {band:?}");
        assert!((0.3..2.5).contains(&r_rms), "{name}: no-rotation rms {r_rms} TECU");
    }
}

#[test]
fn legacy_group_sign_for_phase_doubles_the_doppler() {
    let good = IonoOptions::default();
    let legacy = IonoOptions { legacy_group_sign_for_phase: true, ..good };
    let stec = 30.0 * TECU;
    let (f_up, f_down) = (7.166e9, 8.42e9);
    // group delay is positive, phase delay its negative; legacy gives phase the group sign
    let g = iono_delay(stec, f_down, Observable::Group, &good);
    assert!(g > 0.0);
    assert_eq!(iono_delay(stec, f_down, Observable::Phase, &good), -g);
    assert_eq!(iono_delay(stec, f_down, Observable::Phase, &legacy), g);
    assert_eq!(iono_delay(stec, f_down, Observable::Group, &legacy), g);
    // each leg at its own frequency: the uplink leg is larger by (f_down / f_up)^2 = 1.38
    close_rel(
        iono_delay(stec, f_up, Observable::Group, &good) / g,
        (f_down / f_up).powi(2),
        1e-14,
        "frequency scaling",
    );

    // size on the GR035 day: Doppler error = |legacy - correct| = 2 f K |dSTEC/dt| / f^2
    let f = fixture("ionex");
    let x = Ionex::from_bytes(&data(Z_2013)).unwrap();
    let mut by_station: std::collections::BTreeMap<&str, Vec<f64>> = Default::default();
    for c in f["rates"].as_array().unwrap() {
        let dir = AzEl { az: num(c, "az"), el: num(c, "el"), az_rate: num(c, "az_rate"), el_rate: num(c, "el_rate") };
        let s = slant_tec(&x, &site(c), &dir, at(&x, num(c, "t")), &good).unwrap();
        let doppler = |o: &IonoOptions| -f_down * iono_delay(s.stec_rate, f_down, Observable::Phase, o);
        let err = doppler(&legacy) - doppler(&good);
        close_rel(err, -2.0 * doppler(&good), 1e-12, "sign error = twice the effect");
        by_station.entry(c["station"].as_str().unwrap()).or_default().push(err);
    }
    eprintln!("legacy_group_sign_for_phase: downlink Doppler error at 8.42 GHz on 2013-12-28 (mHz rms / max):");
    let mut all = Vec::new();
    for (name, d) in &by_station {
        let (rms, max) = rms_max(d);
        eprintln!("  {name:9} {:.3} / {:.3}", rms * 1e3, max * 1e3);
        all.extend_from_slice(d);
    }
    let (rms, max) = rms_max(&all);
    assert!((0.2e-3..3e-3).contains(&rms) && max < 10e-3, "rms {rms} max {max}");
}
