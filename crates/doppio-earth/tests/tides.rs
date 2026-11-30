//! Tidal EOP models against the IERS Conventions reference cases, independent Python evaluations
//! (ERFA fundamental arguments) and the reference outputs of the IERS HF-EOP working group.

mod common;

use common::{Rng, data, epoch, f, json, richardson, vec};
use doppio_core::constants::ARCSEC;
use doppio_core::{Epoch, Tt, Ut1};
use doppio_earth::fundarg::{TideArgs, delaunay};
use doppio_earth::subdaily::{
    HfTable, OceanTideModel, SubDaily, desai_sibois_2016, libration_pm, libration_ut1, ocean_tides, ortho_partials,
    ortho_tides,
};
use doppio_earth::zonal::zonal_tides;

const UAS: f64 = ARCSEC * 1e-6;

fn fixture() -> serde_json::Value {
    json(include_str!("fixtures/tides.json"))
}

/// The published IERS test cases. These are the same formulas evaluated in f64 by another program,
/// so round-off alone would allow ~1e-12 relative. The actual limits are properties of the IERS
/// test values themselves (checked by re-evaluating the Fortran formulas in Python):
/// * FUNDARG's values correspond to the unrounded Simon et al. constants (used here): 1e-12 rad;
/// * RG_ZONT2's value was computed with FUNDARG's rounded l' and D constants (1e-11 rad): it is
///   reproduced to 7e-17 s with those and to 8e-14 s with the unrounded ones;
/// * CNMTX / ORTHO_EOP have no external arguments: 1e-10 of their units;
/// * the PMSDNUT2 and UTLIBR values cannot be reproduced from the distributed sources better than
///   4e-7 uas / 5e-7 us/day (2e-8 relative) with either set of constants.
#[test]
fn iers_reference_cases() {
    let fx = fixture();
    let iers = &fx["iers"];

    let c = &iers["FUNDARG"][0];
    let (arg, _) = delaunay(f(&c["in"]["T_jc_since_J2000_TT"]));
    for (a, k) in arg.iter().zip(["L_rad", "LP_rad", "F_rad", "D_rad", "OM_rad"]) {
        assert!((a - f(&c["out"][k])).abs() < 1e-12, "{k}: {a}");
    }

    let c = &iers["RG_ZONT2"][0];
    let tt = Epoch::<Tt>::from_mjd(f(&c["in"]["MJD"]));
    assert_eq!(tt.centuries(), f(&c["in"]["T_jc_since_J2000_TT"]));
    let z = zonal_tides(tt);
    assert!((z.dut1 - f(&c["out"]["DUT_s"])).abs() < 2e-13, "{}", z.dut1);
    assert!((z.dlod - f(&c["out"]["DLOD_s_per_day"])).abs() < 1e-14, "{}", z.dlod);
    // the tabulated LOD coefficients are the derivative of the UT1 ones to the rounding of the table
    assert!((z.dlod + 86_400.0 * z.dut1_rate).abs() < 2e-9, "{}", z.dlod + 86_400.0 * z.dut1_rate);

    let c = &iers["CNMTX"][0];
    let (h, _) = ortho_partials(f(&c["in"]["dmjd"]));
    for (a, b) in h.iter().zip(vec(&c["out"]["h"])) {
        assert!((a - b).abs() < 1e-11, "{a} {b}");
    }

    let c = &iers["ORTHO_EOP"][0];
    let o = ortho_tides(f(&c["in"]["MJD"]));
    assert!((o.dxp / UAS - f(&c["out"]["delta_x_uas"])).abs() < 1e-10);
    assert!((o.dyp / UAS - f(&c["out"]["delta_y_uas"])).abs() < 1e-10);
    assert!((o.dut1 * 1e6 - f(&c["out"]["delta_UT1_us"])).abs() < 1e-10);

    // the IERS libration routines take one MJD for both the sidereal and the Delaunay arguments
    let args = |mjd: f64| TideArgs::new(Epoch::<Tt>::from_mjd(mjd), Epoch::<Ut1>::from_mjd(mjd));
    let c = &iers["PMSDNUT2"][0];
    let l = libration_pm(&args(f(&c["in"]["rmjd"])));
    assert!((l.dxp / UAS - f(&c["out"]["pm_x_uas"])).abs() < 1e-6, "{}", l.dxp / UAS);
    assert!((l.dyp / UAS - f(&c["out"]["pm_y_uas"])).abs() < 1e-6, "{}", l.dyp / UAS);
    for c in iers["UTLIBR"].as_array().unwrap() {
        let l = libration_ut1(&args(f(&c["in"]["rmjd"])));
        assert!((l.dut1 * 1e6 - f(&c["out"]["dUT1_us"])).abs() < 1e-6, "{}", l.dut1 * 1e6);
        assert!((l.dlod * 1e6 - f(&c["out"]["dLOD_us_per_day"])).abs() < 1e-6, "{}", l.dlod * 1e6);
    }
}

/// All models against independent Python evaluations at 40 random epochs 1990-2035 with TT and UT1
/// passed separately (`tools/oracle/earth_models.py`: arguments from ERFA `fal03`.., `gmst82`, tables
/// read from the Fortran sources). Same formulas, so only round-off remains: 1e-11 rad on the
/// arguments (which are ~1e8 arcsec before reduction), 1e-18 rad / 1e-14 s on the models.
#[test]
fn models_against_erfa_based_oracle() {
    let fx = fixture();
    let mut worst = [0.0f64; 5];
    for c in fx["models"].as_array().unwrap() {
        let (tt, ut1) = (epoch::<Tt>(&c["tt"]), epoch::<Ut1>(&c["ut1"]));
        let args = TideArgs::new(tt, ut1);
        for (a, b) in args.arg.iter().zip(vec(&c["args"])) {
            let d = (a - b + std::f64::consts::PI).rem_euclid(std::f64::consts::TAU) - std::f64::consts::PI;
            assert!(d.abs() < 1e-11, "argument {a} vs {b}");
        }
        let z = zonal_tides(tt);
        let zr = vec(&c["zonal"]);
        assert!((z.dut1 - zr[0]).abs() < 2e-12 && (z.dlod - zr[1]).abs() < 1e-15, "zonal {z:?} {zr:?}");

        let check = |name: &str, got: SubDaily, want: &[f64]| -> f64 {
            assert!((got.dxp - want[0]).abs() < 1e-18, "{name} x {} {}", got.dxp, want[0]);
            assert!((got.dyp - want[1]).abs() < 1e-18, "{name} y {} {}", got.dyp, want[1]);
            assert!((got.dut1 - want[2]).abs() < 1e-14, "{name} ut1 {} {}", got.dut1, want[2]);
            if want.len() > 3 {
                assert!((got.dlod - want[3]).abs() < 1e-13, "{name} lod {} {}", got.dlod, want[3]);
            }
            (got.dxp - want[0]).abs().max((got.dyp - want[1]).abs())
        };
        let desai = ocean_tides(OceanTideModel::DesaiSibois2016, &args);
        worst[0] = worst[0].max(check("desai", desai, &vec(&c["desai"])));
        assert_eq!(args.ut1_mjd, f(&c["ut1_mjd"]));
        let ortho = ocean_tides(OceanTideModel::Iers2010, &args);
        worst[1] = worst[1].max(check("ortho", ortho, &vec(&c["ortho"])));
        let lib = libration_pm(&args) + libration_ut1(&args);
        worst[2] = worst[2].max(check("libration", lib, &vec(&c["libration"])));
        assert_eq!(ocean_tides(OceanTideModel::None, &args), SubDaily::default());
        // the two ocean-tide models describe the same physics
        worst[3] = worst[3].max((desai.dxp - ortho.dxp).abs().max((desai.dyp - ortho.dyp).abs()));
        worst[4] = worst[4].max((desai.dut1 - ortho.dut1).abs());
    }
    eprintln!(
        "max |rust - python|: Desai {:.1e} rad, ortho {:.1e} rad, libration {:.1e} rad; \
         max |Desai - IERS2010| = {:.1} uas, {:.2} us",
        worst[0],
        worst[1],
        worst[2],
        worst[3] / UAS,
        worst[4] * 1e6
    );
    // measured over these epochs: 76 uas (2.3 mm at the Earth's surface) and 3.8 us (1.7 mm)
    assert!(worst[3] < 100.0 * UAS && worst[4] < 6e-6);
    assert_eq!(desai_sibois_2016().len(), 159);
}

/// The harmonic-table evaluator against the reference outputs computed by J. Gipson's Fortran
/// (`hfeop_xyu_mod.f`) for four models over CONT17, 360 hourly epochs each. The reference prints two
/// decimals (uas, us, us/day; rates x1000 per second): half a unit of the last digit is 0.005. The
/// tolerance is 0.006 because the reference code's fundamental arguments are off by ~7e-7 rad
/// (coefficient typos in its Omega and l' polynomials): a faithful port of it reproduces the files to
/// 0.00500, the same port with IERS arguments to 0.0057 (`tools/oracle/earth_hfeop_check.py`).
#[test]
fn harmonic_tables_against_hfeop_wg_reference() {
    for model in ["2017a_astro", "madzak", "abn_comb_2012", "fes2012"] {
        let table = HfTable::parse(&data(&format!("hfeop/{model}_xyu.txt"))).unwrap();
        let reference = data(&format!("hfeop/{model}_xyu.out"));
        let (mut n, mut worst) = (0, [0.0f64; 2]);
        for line in reference.lines() {
            let parts: Vec<&str> = line.split('|').collect();
            if parts.len() < 3 || !parts[0].trim_start().starts_with("58") {
                continue;
            }
            let num = |s: &str| s.split_whitespace().map(|v| v.parse::<f64>().unwrap()).collect::<Vec<f64>>();
            let (val, rate) = (num(parts[1]), num(parts[2]));
            // the reference program steps MJD(UTC) by 1/24 from 58085 and uses TT - UT1 = 68.931118 s
            let ut1 = Epoch::<Ut1>::new(58_085 + n / 24, f64::from(n % 24) * 3600.0);
            let tt = Epoch::<Tt>::new(ut1.day(), ut1.sec() + 68.931_118);
            let r = table.eval(&TideArgs::new(tt, ut1));
            let got = [r.dxp / UAS, r.dyp / UAS, r.dut1 * 1e6, r.dlod * 1e6];
            let got_rate = [r.dxp_rate / UAS * 1e3, r.dyp_rate / UAS * 1e3, r.dut1_rate * 1e9];
            for k in 0..4 {
                worst[0] = worst[0].max((got[k] - val[k]).abs());
            }
            for k in 0..3 {
                worst[1] = worst[1].max((got_rate[k] - rate[k]).abs());
            }
            n += 1;
        }
        assert_eq!(n, 360, "{model}");
        eprintln!(
            "{model}: {} terms, max |value diff| = {:.4}, max |rate diff| = {:.4} (print units)",
            table.len(),
            worst[0],
            worst[1]
        );
        assert!(worst[0] < 0.006 && worst[1] < 0.006, "{model}: {worst:?}");
    }
}

/// Analytic rates against Richardson-extrapolated central differences of the values (the values
/// themselves are verified above). Steps: 30 s for the sub-daily models (truncation (w h)^4 ~ 1e-9),
/// 1 h for the zonal tides (periods >= 5 d). Tolerance 1e-7 of the largest rate of each quantity.
#[test]
fn analytic_rates_match_numerical_derivatives() {
    let mut rng = Rng(11);
    let mut worst = [0.0f64; 3];
    for _ in 0..200 {
        let tt = Epoch::<Tt>::new(47_892 + (rng.next() * 16_800.0) as i32, rng.next() * 86_400.0);
        let ut1 = Epoch::<Ut1>::new(tt.day(), tt.sec() - 60.0 - 10.0 * rng.next());
        let at = |dt: f64| TideArgs::new(tt + dt, ut1 + dt);
        let models: [&dyn Fn(&TideArgs) -> SubDaily; 4] = [
            &|a| ocean_tides(OceanTideModel::DesaiSibois2016, a),
            &|a| ocean_tides(OceanTideModel::Iers2010, a),
            &libration_pm,
            &libration_ut1,
        ];
        for (i, model) in models.iter().enumerate() {
            let v = model(&at(0.0));
            let num = [
                richardson(|dt| model(&at(dt)).dxp, 30.0),
                richardson(|dt| model(&at(dt)).dyp, 30.0),
                richardson(|dt| model(&at(dt)).dut1, 30.0),
            ];
            // scales: 700 uas and 60 us at 2 cycles/day
            let w = 1.5e-4;
            assert!((v.dxp_rate - num[0]).abs() < 1e-7 * 700.0 * UAS * w, "model {i} x: {} {}", v.dxp_rate, num[0]);
            assert!((v.dyp_rate - num[1]).abs() < 1e-7 * 700.0 * UAS * w, "model {i} y: {} {}", v.dyp_rate, num[1]);
            assert!((v.dut1_rate - num[2]).abs() < 1e-7 * 60e-6 * w, "model {i} ut1: {} {}", v.dut1_rate, num[2]);
            worst[0] = worst[0].max(v.dxp_rate.abs().max(v.dyp_rate.abs()));
            worst[1] = worst[1].max(v.dut1_rate.abs());
            // LOD is minus the UT1 rate (table rounding: 0.01 us/day for Desai, 0.1 for libration)
            assert!((v.dlod + 86_400.0 * v.dut1_rate).abs() < 1.5e-6, "model {i} lod: {} {}", v.dlod, v.dut1_rate);
        }
        let z = zonal_tides(tt);
        let num = richardson(|dt| zonal_tides(tt + dt).dut1, 3600.0);
        assert!((z.dut1_rate - num).abs() < 1e-7 * 2e-8, "zonal: {} {num}", z.dut1_rate);
        worst[2] = worst[2].max(z.dut1_rate.abs());
    }
    eprintln!(
        "largest rates: polar motion {:.2e} rad/s, sub-daily UT1 {:.2e} s/s, zonal UT1 {:.2e} s/s",
        worst[0], worst[1], worst[2]
    );
}

#[test]
fn hf_table_parser_fails_loudly() {
    assert!(HfTable::parse("# only a comment\n").is_err());
    assert!(HfTable::parse("K1 1 0 0 0 0 0 165.555 0.99727 1 2 3 4 5 6 7\n").is_err()); // 16 fields
    assert!(HfTable::parse("K1 1 0 0 x 0 0 165.555 0.99727 1 2 3 4 5 6 7 8\n").is_err());
    assert!(HfTable::parse("Mf 0 0 0 2 0 2 075.555 13.66 1 2 3 4 5 6 7 8\n").is_err()); // not sub-daily
    let t = HfTable::parse("K1 1 0 0 0 0 0 165.555 0.99727 1 2 3 4 5 6 7 8\n").unwrap();
    assert_eq!(t.len(), 1);
}
