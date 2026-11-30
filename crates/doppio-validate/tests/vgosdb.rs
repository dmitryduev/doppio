//! Typed vgosDB session view against netCDF4-python (tools/oracle/validate_vgosdb.py).

mod common;

use common::{f64s, strs};
use doppio_core::time::Scale;
use doppio_core::{Epoch, Mat3, State, Vec3};
use doppio_validate::{AxisType, Session, WithRate, Wrapper};
use serde_json::Value;

/// Exact comparison (values are read, not computed; the few unit conversions are single IEEE
/// operations done identically by the oracle).
#[track_caller]
fn same(got: &[f64], want: &Value, what: &str) {
    let want = f64s(want);
    assert_eq!(got.len(), want.len(), "{what}: length");
    for (i, (g, w)) in got.iter().zip(&want).enumerate() {
        assert!(g.to_bits() == w.to_bits() || (g.is_nan() && w.is_nan()), "{what}[{i}]: {g:e} != {w:e}");
    }
}

#[track_caller]
fn same_rate(got: &WithRate, fx: &Value, key: &str) {
    same(&got.value, &fx[key], key);
    same(&got.rate, &fx[format!("{key}_rate")], &format!("{key}_rate"));
}

#[track_caller]
fn same_epochs<S: Scale>(got: &[Epoch<S>], want: &Value, what: &str) {
    let flat: Vec<f64> = got.iter().flat_map(|e| [e.day() as f64, e.sec()]).collect();
    let want: Vec<f64> = want.as_array().unwrap().iter().flat_map(f64s).collect();
    assert_eq!(flat, want, "{what}");
}

fn flat3(v: &[Vec3]) -> Vec<f64> {
    v.iter().flat_map(|p| p.to_array()).collect()
}

fn flat_mats(m: impl Iterator<Item = Mat3>) -> Vec<f64> {
    m.flat_map(|m| m.0.into_iter().flatten().collect::<Vec<_>>()).collect()
}

fn flat_states(s: &[State]) -> Vec<f64> {
    s.iter().flat_map(|s| [s.pos.to_array(), s.vel.to_array()].concat()).collect()
}

#[test]
fn intensive_typed_view_matches_oracle() {
    let fx = &common::fixture("vgosdb_i13363.json")["vgosdb"];
    let s = Session::open(common::intensive()).unwrap();

    assert_eq!(s.wrapper.path.file_name().unwrap().to_str().unwrap(), fx["wrapper"].as_str().unwrap());
    assert_eq!(s.name, fx["name"].as_str().unwrap());
    assert_eq!(s.calc_version, fx["calc_version"].as_f64().unwrap());
    assert_eq!(s.producer, fx["producer"].as_str().unwrap());
    assert_eq!(s.ephemeris, fx["ephemeris"].as_str().unwrap());
    assert_eq!(s.nutation, fx["nutation"].as_str().unwrap());
    assert_eq!(s.tai_minus_utc, fx["tai_minus_utc"].as_f64().unwrap());
    assert_eq!(s.station_sign, fx["station_sign"].as_f64().unwrap());
    assert_eq!(
        (s.obs.len(), s.scans.epoch.len()),
        (fx["nobs"].as_u64().unwrap() as usize, fx["nscan"].as_u64().unwrap() as usize)
    );

    // catalogues and per-station scan tables
    let stations = fx["stations"].as_array().unwrap();
    assert_eq!(s.stations.len(), stations.len());
    for (st, w) in s.stations.iter().zip(stations) {
        assert_eq!(st.name, w["name"].as_str().unwrap());
        same(&st.xyz.to_array(), &w["xyz"], "xyz");
        assert_eq!(st.axis_type, AxisType::from_calc(w["axis_type"].as_i64().unwrap()).unwrap());
        assert_eq!(st.axis_offset, w["axis_offset"].as_f64().unwrap());
        same(&st.axis_tilt, &w["axis_tilt"], "axis_tilt");
        let row: Vec<i64> = st.row.iter().map(|r| r.map_or(-1, |r| r as i64)).collect();
        assert_eq!(row, w["row"].as_array().unwrap().iter().map(|v| v.as_i64().unwrap()).collect::<Vec<_>>());
        assert!(st.scan.iter().enumerate().all(|(r, &sc)| st.row[sc] == Some(r)));
        for (got, key) in [
            (&st.az, "az"),
            (&st.el, "el"),
            (&st.axis_delay, "axis_delay"),
            (&st.trop_dry, "trop_dry"),
            (&st.trop_wet, "trop_wet"),
            (&st.nmf_dry, "nmf_dry"),
            (&st.nmf_wet, "nmf_wet"),
        ] {
            same_rate(got, w, key);
        }
        for (got, key) in [
            (&st.cable, "cable"),
            (&st.temperature, "temperature"),
            (&st.pressure, "pressure"),
            (&st.humidity, "humidity"),
        ] {
            same(got, &w[key], key);
        }
    }
    let sources = fx["sources"].as_array().unwrap();
    assert_eq!(s.sources.len(), sources.len());
    for (src, w) in s.sources.iter().zip(sources) {
        assert_eq!(
            (src.name.as_str(), src.ra, src.dec),
            (w["name"].as_str().unwrap(), w["ra"].as_f64().unwrap(), w["dec"].as_f64().unwrap())
        );
    }

    // observations
    let (o, w) = (&s.obs, &fx["obs"]);
    same_epochs(&o.epoch, &w["epoch"], "obs epoch");
    let n = o.len();
    assert_eq!((0..n).map(|i| o.station(i, 0).to_string()).collect::<Vec<_>>(), strs(&w["sta1"]));
    assert_eq!((0..n).map(|i| o.station(i, 1).to_string()).collect::<Vec<_>>(), strs(&w["sta2"]));
    assert_eq!((0..n).map(|i| o.source(i).to_string()).collect::<Vec<_>>(), strs(&w["src"]));
    for (got, key) in [
        (&o.delay, "delay"),
        (&o.delay_sigma, "delay_sigma"),
        (&o.rate, "rate"),
        (&o.rate_sigma, "rate_sigma"),
        (&o.ambiguity, "ambiguity"),
        (&o.iono_delay, "iono_delay"),
        (&o.iono_rate, "iono_rate"),
        (&o.iono_delay_sigma, "iono_delay_sigma"),
        (&o.iono_rate_sigma, "iono_rate_sigma"),
    ] {
        same(got, &w[key], key);
    }
    same(&o.delay_flag.iter().map(|&f| f as f64).collect::<Vec<_>>(), &w["delay_flag"], "delay_flag");
    same(&o.iono_flag.iter().map(|&f| f as f64).collect::<Vec<_>>(), &w["iono_flag"], "iono_flag");
    for k in 0..2 {
        same(&o.cable[k], &w["cable"][k], "obs cable");
        same(&o.temperature[k], &w["temperature"][k], "obs temperature");
        same(&o.pressure[k], &w["pressure"][k], "obs pressure");
        same(&o.humidity[k], &w["humidity"][k], "obs humidity");
    }
    assert_eq!(
        s.obs_scan,
        fx["obs_scan"].as_array().unwrap().iter().map(|v| v.as_u64().unwrap() as usize).collect::<Vec<_>>()
    );
    same(&s.group_delay_raw, &fx["group_delay_raw"], "group_delay_raw");
    same(&s.num_ambig.iter().map(|&v| v as f64).collect::<Vec<_>>(), &fx["num_ambig"], "num_ambig");
    same(&s.snr, &fx["snr"], "snr");
    assert_eq!(String::from_utf8(s.quality_code.clone()).unwrap(), fx["quality_code"].as_str().unwrap());

    // scans: Calc's a-priori model state
    let (sc, w) = (&s.scans, &fx["scans"]);
    same_epochs(&sc.epoch, &w["epoch"], "scan epoch");
    assert_eq!(sc.source.iter().map(|&k| s.sources[k].name.clone()).collect::<Vec<_>>(), strs(&w["source"]));
    same(&flat_mats(sc.rot.iter().map(|r| r.m)), &w["rot_m"], "rot_m");
    same(&flat_mats(sc.rot.iter().map(|r| r.dm)), &w["rot_dm"], "rot_dm");
    same(&flat_mats(sc.rot_ddm.iter().copied()), &w["rot_ddm"], "rot_ddm");
    same(&sc.ut1_minus_tai, &w["ut1_minus_tai"], "ut1_minus_tai");
    same(&sc.polar_motion.concat(), &w["polar_motion"], "polar_motion");
    same(&sc.nut_xys.concat(), &w["nut_xys"], "nut_xys");
    same(&sc.nut_xys_rate.concat(), &w["nut_xys_rate"], "nut_xys_rate");
    same(&flat3(&sc.earth.iter().map(|e| e.pos).collect::<Vec<_>>()), &w["earth_pos"], "earth_pos");
    same(&flat3(&sc.earth.iter().map(|e| e.vel).collect::<Vec<_>>()), &w["earth_vel"], "earth_vel");
    same(&flat3(&sc.earth_acc), &w["earth_acc"], "earth_acc");
    same(&flat_states(&sc.sun), &w["sun"], "sun");
    same(&flat_states(&sc.moon), &w["moon"], "moon");

    // theoreticals
    let (t, w) = (&s.theo, &fx["theo"]);
    same(&t.delay, &w["delay"], "theo delay");
    same(&t.rate, &w["rate"], "theo rate");
    same_epochs(&t.coord_time, &w["coord_time"], "coord_time");
    for (got, key) in [(&t.bend, "bend"), (&t.earth_tide, "earth_tide"), (&t.pole_tide, "pole_tide")] {
        same_rate(got, w, key);
    }
    for (got, key) in [
        (&t.bend_sun, "bend_sun"),
        (&t.bend_sun_higher, "bend_sun_higher"),
        (&t.ocean_load, "ocean_load"),
        (&t.ocean_load_old, "ocean_load_old"),
        (&t.ocean_pole_tide_load, "ocean_pole_tide_load"),
        (&t.hf_wobble, "hf_wobble"),
        (&t.hf_ut1, "hf_ut1"),
        (&t.libration_wobble, "libration_wobble"),
        (&t.libration_ut1, "libration_ut1"),
        (&t.wobble_x, "wobble_x"),
        (&t.wobble_y, "wobble_y"),
        (&t.pole_tide_old_restore, "pole_tide_old_restore"),
        (&t.tilt_remover, "tilt_remover"),
    ] {
        same_rate(got.as_ref().unwrap_or_else(|| panic!("{key} missing")), w, key);
    }
    let (p, w) = (&s.partials, &fx["partials"]);
    same(&flat3(&p.site_delay), &w["site_delay"], "site_delay");
    same(&flat3(&p.site_rate), &w["site_rate"], "site_rate");
    same(&p.radec_delay.concat(), &w["radec_delay"], "radec_delay");
    same(&p.radec_rate.concat(), &w["radec_rate"], "radec_rate");

    // the EOP table Calc interpolated; mas -> rad differs from the oracle's constant by <= 1 ulp
    let (e, w) = (s.erp_table.as_ref().unwrap(), &fx["erp_table"]);
    assert_eq!(
        (e.ut1_start.mjd(), e.ut1_step),
        (w["ut1_start_mjd"].as_f64().unwrap(), w["ut1_step"].as_f64().unwrap())
    );
    assert_eq!(
        (e.wobble_start.mjd(), e.wobble_step),
        (w["wobble_start_mjd"].as_f64().unwrap(), w["wobble_step"].as_f64().unwrap())
    );
    same(&e.ut1_minus_tai, &w["ut1_minus_tai"], "erp ut1");
    for (g, w) in e.wobble.concat().iter().zip(f64s(&w["wobble"])) {
        assert!((g - w).abs() <= 4.0 * f64::EPSILON * w.abs(), "erp wobble {g:e} {w:e}");
    }
}

/// Concrete values of the first observation, typed by hand from an ncdump of the session
/// (independent of both the Rust reader and the JSON fixture).
#[test]
fn intensive_concrete_values() {
    let s = Session::open(common::intensive()).unwrap();
    assert_eq!((s.name.as_str(), s.obs.len(), s.stations.len(), s.sources.len()), ("I13363", 31, 2, 9));
    assert_eq!(format!("{:.9}", s.obs.epoch[0]), "2013-12-29T06:00:14.999987037 UTC");
    assert_eq!((s.obs.station(0, 0), s.obs.station(0, 1), s.obs.source(0)), ("KOKEE", "WETTZELL", "0059+581"));
    assert_eq!(s.obs.delay[0], 0.01042989050211793);
    assert_eq!(s.obs.delay_sigma[0], 7.174733029913227e-12);
    assert_eq!(s.obs.rate[0], -2.0601426071172451e-07);
    assert_eq!(s.obs.iono_delay[0], 9.532791800060414e-10);
    assert_eq!(s.obs.ambiguity[0], 5.000000058430487e-08);
    assert_eq!(&s.obs.delay_flag[..3], [0, 0, 8]);
    // obs 2 needed one ambiguity: full = raw + n * spacing
    assert_eq!(
        (s.group_delay_raw[1], s.num_ambig[1], s.obs.delay[1]),
        (-0.00679745078291822, -1, -0.006797500782918804)
    );
    assert!((s.obs.delay[1] - (s.group_delay_raw[1] - s.obs.ambiguity[1])).abs() < 1e-17);
    assert_eq!(s.theo.delay[0], 0.01047052602826857);
    assert_eq!(s.theo.rate[0], -2.0601428121052021e-07);
    assert_eq!(s.theo.bend.value[0], 2.424526820224069e-10);
    assert_eq!(s.stations[0].xyz, Vec3::new(-5543837.773, -2054566.849, 2387852.458));
    assert_eq!(
        (s.stations[0].axis_offset, s.stations[1].axis_offset, s.stations[0].axis_type),
        (0.5182, 0.0, AxisType::AzEl)
    );
    assert_eq!((s.sources[0].ra, s.sources[0].dec), (0.27385396839018517, 1.0193262749250989));
    assert_eq!(s.scans.ut1_minus_tai[0], -35.09368556996046);
    assert_eq!(s.scans.polar_motion[0], [1.9363132994712363e-07, 1.5371085573384927e-06]);
    assert_eq!(s.scans.nut_xys[0], [0.001378628020556198, -4.213783168018467e-05, 3.799518202085791e-08]);
    assert_eq!(s.scans.earth[0].vel, Vec3::new(-30019.987980985537, -3651.7137428930337, -1584.4827893114923));
    assert_eq!(s.scans.sun[0].pos.x, 19160179640.511047);
    assert_eq!(s.tai_minus_utc, 35.0);
    assert_eq!((s.calc_version, s.ephemeris.as_str(), s.nutation.as_str()), (11.0, "DE405JPL", "IAU2006"));
    // met converted to SI: 13.6 C, 886.9 hPa, RH 100 % at KOKEE
    assert_eq!(
        (s.obs.temperature[0][0], s.obs.pressure[0][0], s.obs.humidity[0][0]),
        (13.6 + 273.15, 886.9 * 100.0, 1.0)
    );
    assert_eq!(s.obs.cable[0][0], 2.4249739486488855e-12);

    // transpose trap: the stored block is M^T. The third COLUMN of TRF->CRF is the CIP direction
    // (X, Y, ~1) up to polar motion (< 2e-6 rad); with the stored (untransposed) block it would be
    // off by the Earth-rotation-mixed terms (~1e-3).
    for (r, xys) in s.scans.rot.iter().zip(&s.scans.nut_xys) {
        assert!((r.m.0[0][2] - xys[0]).abs() < 2e-6 && (r.m.0[1][2] - xys[1]).abs() < 2e-6);
        assert!((r.m.0[2][0] - xys[0]).abs() > 1e-5, "row 3 is not the CIP: the matrix is not symmetric");
        // orthonormal to rounding; derivative = Earth rotation, 7.2921e-5 rad/s about the crust z axis:
        // dM * z_trf (third COLUMN) is ~0, while the third ROW is Omega * sin(angle CIP - z_crf) ~ 1e-7
        let i = r.m * r.m.transpose();
        assert!((0..3).all(|k| (i.0[k][k] - 1.0).abs() < 1e-14));
        let col2 = Vec3::new(r.dm.0[0][2], r.dm.0[1][2], r.dm.0[2][2]);
        assert!((r.dm.row(0).norm() - 7.2921e-5).abs() < 1e-8 && col2.norm() < 1e-9 && r.dm.row(2).norm() > 5e-8);
    }
    // dM M^T is the cross-product matrix of the Earth's angular velocity in the celestial frame:
    // antisymmetric, |omega| = 7.292115e-5 rad/s (1e-11: LOD and precession), directed along the CIP
    for (r, xys) in s.scans.rot.iter().zip(&s.scans.nut_xys) {
        let w = r.dm * r.m.transpose();
        assert!((0..3).all(|i| (0..3).all(|j| (w.0[i][j] + w.0[j][i]).abs() < 1e-18)));
        let omega = Vec3::new(w.0[2][1], w.0[0][2], w.0[1][0]);
        assert!((omega.norm() - 7.292115e-5).abs() < 1e-11, "{:e}", omega.norm());
        assert!((omega.unit() - Vec3::new(xys[0], xys[1], 1.0).unit()).norm() < 1e-6);
    }
    // station-based terms normalised to their physical sign (this db2vgosDB session stores -1 x)
    assert_eq!(s.station_sign, -1.0);
    let kokee = &s.stations[0];
    assert_eq!(kokee.trop_dry.value[0], 8.444427099321187e-09);
    assert_eq!(kokee.axis_delay.value[0], -1.0504706124003586e-09);
    for st in &s.stations {
        for r in 0..st.scan.len() {
            // -AO cos(el) / c to 1e-5 relative (Calc uses the refracted elevation)
            let model = -st.axis_offset * st.el.value[r].cos() / doppio_core::constants::C;
            assert!((st.axis_delay.value[r] - model).abs() <= 1e-5 * model.abs(), "{}", st.name);
            assert!(
                st.trop_dry.value[r] > 0.0
                    && st.trop_wet.value[r] > 0.0
                    && st.nmf_dry.value[r] >= 1.0
                    && st.nmf_wet.value[r] >= 1.0
            );
        }
    }
    // coordinate time at site 1 is TDB: TDB - TT = -1.49e-4 s at the end of December (+- 2 us topocentric)
    for (ct, utc) in s.theo.coord_time.iter().zip(&s.obs.epoch) {
        let d = (ct.day() - utc.to_tt().day()) as f64 * 86400.0 + ct.sec() - utc.to_tt().sec();
        assert!((d + 1.482e-4).abs() < 1.0e-6, "TDB - TT = {d}");
    }
    let e = s.erp_table.as_ref().unwrap();
    assert_eq!((e.ut1_start.mjd(), e.ut1_step, e.ut1_minus_tai.len(), e.wobble.len()), (56647.0, 86400.0, 15, 15));
    assert_eq!(e.ut1_minus_tai[0], -35.083042);
}

#[test]
fn wrapper_selection() {
    let dir = common::intensive();
    // V006 exists as iGSFC_kall, iGSFC_kngs and iIVS_kall: the complete IVS manifest wins
    let newest = Wrapper::newest(&dir).unwrap();
    assert_eq!(newest.file_name().unwrap(), "20131229-i13363_V006_iIVS_kall.wrp");
    let w = Wrapper::open(&newest).unwrap();
    assert_eq!(w.session, "I13363");
    let e = w.find("ObsEdit", "GroupDelayFull", Some("X")).unwrap().unwrap();
    assert_eq!(e.file, "GroupDelayFull_iGSFC_bX.nc");
    assert_eq!(w.find("Scan", "Ephemeris", None).unwrap().unwrap().file, "Ephemeris_kDE405JPL.nc");
    assert!(w.entries.iter().all(|e| w.path_of(e).is_file()), "every referenced file exists");
    // the NGS-subset wrapper has no theoreticals: opening it as a Session must fail loudly
    let err = Session::open_wrapper(dir.join("20131229-i13363_V006_iGSFC_kngs.wrp")).unwrap_err();
    assert!(matches!(err, doppio_core::Error::Missing(_)), "{err}");
    assert!(Wrapper::newest(dir.join("Scan")).is_err());
    // untyped access to anything else through the wrapper
    let s = Session::open(&dir).unwrap();
    let f = s.file("Solve", "CalcInfo", None).unwrap().unwrap();
    assert_eq!(f.var("SiteZenithDelay").unwrap().f64s().unwrap(), [7.0, 7.0]);
    assert_eq!(s.station_file(0, "Dis-OceanLoad").unwrap().unwrap().var("Dis-OceanLoad").unwrap().shape, [31, 2, 3]);
    assert!(s.file("Solve", "NoSuchFile", None).unwrap().is_none());
}

/// Every downloaded session opens; invariants that hold for any session.
#[test]
fn downloaded_sessions_open() {
    for dir in common::downloaded_sessions() {
        let s = Session::open(&dir).unwrap_or_else(|e| panic!("{}: {e}", dir.display()));
        let n = s.obs.len();
        let expect_sign = if s.producer.starts_with("db2vgosDB") { -1.0 } else { 1.0 };
        assert_eq!(s.station_sign, expect_sign, "{}: {}", s.name, s.producer);
        assert!(s.producer.starts_with("db2vgosDB") || s.producer.starts_with("vgosDbCalc"), "{}", s.producer);
        for i in 0..n {
            assert_eq!(s.scans.epoch[s.obs_scan[i]], s.obs.epoch[i]);
            assert_eq!(s.scans.source[s.obs_scan[i]], s.obs.src[i]);
            let (a, b) = (s.station_row(i, 0), s.station_row(i, 1));
            assert!(
                a.0 != b.0 && s.stations[a.0].scan[a.1] == s.obs_scan[i] && s.stations[b.0].scan[b.1] == s.obs_scan[i]
            );
            // ambiguity bookkeeping: full = raw + n * spacing, to rounding of the stored doubles
            let full = s.group_delay_raw[i] + s.num_ambig[i] as f64 * s.obs.ambiguity[i];
            assert!((s.obs.delay[i] - full).abs() < 1e-15, "{} obs {i}", s.name);
        }
        let iono = s.obs.iono_delay.iter().filter(|v| v.is_finite()).count();
        let met = s.stations.iter().filter(|st| st.pressure.iter().all(|p| p.is_finite())).count();
        let cable = s.stations.iter().filter(|st| st.cable.iter().all(|p| p.is_finite())).count();
        eprintln!(
            "{:8} {:28} Calc {:5} {:9} obs {n:5} scans {:4} stations {:2} (met {met}, cable {cable}) sources {:3} iono {iono:5} sign {:+}",
            s.name,
            s.producer.split_whitespace().take(2).collect::<Vec<_>>().join(" "),
            s.calc_version,
            s.ephemeris,
            s.scans.epoch.len(),
            s.stations.len(),
            s.sources.len(),
            s.station_sign
        );
    }
}

/// The stored rotation matrix is the CIO-based IAU 2000/2006 chain fed with the stored EOP:
/// `Rot-CF2J2K` (transposed) against ERFA's `c2tcio(c2ixys(X, Y, s), era00(UT1), pom00(xp, yp, s'))`
/// built by the oracle from the UT1-TAI, polar motion and X/Y/s of the same session. Verifies in one
/// go the transpose, the meaning and units of the stored EOP and the scan time tags, for Calc 10 and
/// Calc 11. Agreement is at rounding level (measured <= 2.8e-14); asserted 1e-13 (0.02 uas).
#[test]
fn stored_rotation_matrix_is_erfa_of_stored_eop() {
    let fx = &common::fixture("vgosdb_i13363.json")["erfa_rot"];
    let check = |s: &Session, want: &serde_json::Value| {
        let want = f64s(want);
        let got = flat_mats(s.scans.rot.iter().take(want.len() / 9).map(|r| r.m));
        let worst = got.iter().zip(&want).map(|(g, w)| (g - w).abs()).fold(0.0, f64::max);
        eprintln!(
            "{:8} Calc {:5}: max |Rot-CF2J2K^T - ERFA(stored EOP)| = {worst:.2e} over {} scans",
            s.name,
            s.calc_version,
            want.len() / 9
        );
        assert!(got.len() == want.len() && worst < 1e-13, "{}: {worst:e}", s.name);
        // the untransposed block is not it: off by O(1) in the Earth-rotation part
        let untransposed = flat_mats(s.scans.rot.iter().take(want.len() / 9).map(|r| r.m.transpose()));
        assert!(untransposed.iter().zip(&want).map(|(g, w)| (g - w).abs()).fold(0.0, f64::max) > 0.1);
    };
    check(&Session::open(common::intensive()).unwrap(), &fx["committed"]);
    for dir in common::downloaded_sessions() {
        if let Some(want) = fx.get(dir.file_name().unwrap().to_str().unwrap()) {
            check(&Session::open(&dir).unwrap(), want);
        }
    }
}

/// Stored a-priori UT1 / polar motion of every scan minus a 4-point Lagrange interpolation of the
/// daily table Calc interpolated (`Solve/CalcERP`). Returns per scan (hours since the first scan,
/// dUT1 [s], dxp [rad], dyp [rad]).
fn erp_minus_table(s: &Session) -> Vec<[f64; 4]> {
    let e = s.erp_table.as_ref().unwrap();
    let grid = |n: usize, step: f64| (0..n).map(|i| i as f64 * step).collect::<Vec<_>>();
    let interp = |xs: &[f64], ys: &[f64], x: f64| {
        let k = doppio_core::interp::window(xs, x, 4);
        doppio_core::interp::lagrange(&xs[k..k + 4], &ys[k..k + 4], x).0
    };
    let (tu, tw) = (grid(e.ut1_minus_tai.len(), e.ut1_step), grid(e.wobble.len(), e.wobble_step));
    let (wx, wy): (Vec<f64>, Vec<f64>) = e.wobble.iter().map(|w| (w[0], w[1])).unzip();
    let t0 = s.scans.epoch[0];
    (0..s.scans.epoch.len())
        .map(|i| {
            let t = s.scans.epoch[i];
            let (xu, xw) = (t.since(e.ut1_start), t.since(e.wobble_start));
            [
                t.since(t0) / 3600.0,
                s.scans.ut1_minus_tai[i] - interp(&tu, &e.ut1_minus_tai, xu),
                s.scans.polar_motion[i][0] - interp(&tw, &wx, xw),
                s.scans.polar_motion[i][1] - interp(&tw, &wy, xw),
            ]
        })
        .collect()
}

/// The EOP table (sign of TAI-UT1, mas -> rad, epochs) is consistent with the per-scan a-priori
/// values: a plain 4-point Lagrange interpolation lands within 3 us / 30 uas of Calc's spline
/// (which treats the zonal tides separately), where a sign, unit or one-day error gives >= 1 ms.
#[test]
fn erp_table_matches_scan_apriori() {
    let s = Session::open(common::intensive()).unwrap();
    for [_, du, dx, dy] in erp_minus_table(&s) {
        assert!(du.abs() < 3e-6 && dx.abs() < 1.5e-10 && dy.abs() < 1.5e-10, "{du:e} {dx:e} {dy:e}");
    }
}

/// The a-priori UT1 and polar motion Calc stores per scan (and builds `Rot-CF2J2K` from) contain no
/// sub-daily ocean-tide or libration terms: over a 24-h session they differ from the interpolated
/// daily table by a smooth curve only. After removing a quadratic the scatter is < 0.5 us in UT1 and
/// < 5 uas in polar motion (measured 0.15-0.25 us, 0.1-1.5 uas, all of it the window switches of
/// the 4-point interpolant), against ~10 us / ~150 uas rms if the diurnal and semidiurnal tides were
/// in. They are delivered as separate contributions (`Cal-HiFreqERP`, `Cal-HiFreqLibration`) instead.
#[test]
fn apriori_erp_has_no_subdaily_terms() {
    for dir in common::downloaded_sessions() {
        let s = Session::open(&dir).unwrap();
        let d = erp_minus_table(&s);
        let span = d.last().unwrap()[0];
        if span < 12.0 {
            continue;
        }
        let design: Vec<f64> = d.iter().flat_map(|r| [1.0, r[0], r[0] * r[0]]).collect();
        let scatter = |k: usize| {
            let y: Vec<f64> = d.iter().map(|r| r[k]).collect();
            let fit = doppio_validate::lsq::solve(&design, &y, &vec![1.0; y.len()], 3).unwrap();
            (fit.chi2 / y.len() as f64).sqrt()
        };
        let (ut1, xp, yp) = (scatter(1), scatter(2), scatter(3));
        eprintln!(
            "{:8} {span:.1} h: detrended scatter of a-priori minus table: UT1 {:.3} us, xp {:.2} uas, yp {:.2} uas",
            s.name,
            ut1 * 1e6,
            xp / 4.848e-12,
            yp / 4.848e-12
        );
        assert!(ut1 < 0.5e-6 && xp < 2.4e-11 && yp < 2.4e-11, "{}", s.name);
        // while the contributions Calc stores for the analyst are far from negligible
        let hf = s.theo.hf_ut1.as_ref().unwrap().value.iter().fold(0.0f64, |m, v| m.max(v.abs()));
        assert!(hf > 2e-11, "{hf:e}");
    }
}
