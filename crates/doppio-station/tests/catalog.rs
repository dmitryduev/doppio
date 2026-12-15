//! The embedded station catalogue: coverage, alias lookup, ITRF2020 positions against an
//! independent Python evaluation of the raw files, and the legacy catalogue.

mod common;

use common::{f, fixture, test_data, vec3};
use doppio_core::constants::MAS;
use doppio_core::{Epoch, State, Tt, Vec3};
use doppio_station::itrf::itrf93_to_itrf2020;
use doppio_station::legacy;
use doppio_station::station::YEAR;
use doppio_station::{Mount, Station, StationCatalog};

fn epoch(date: &str) -> Epoch<Tt> {
    Epoch::parse(date).unwrap()
}

#[test]
fn builtin_coverage_and_aliases() {
    let cat = StationCatalog::builtin().unwrap();
    let st = cat.stations();
    let count = |pred: &dyn Fn(&Station) -> bool| st.iter().filter(|s| pred(s)).count();
    let (itrf, rfc, old) = (
        count(&|s| s.provenance.starts_with("ITRF2020-u2024")),
        count(&|s| s.provenance.starts_with("RFC")),
        count(&|s| s.provenance.starts_with("pypride")),
    );
    eprintln!(
        "builtin: {} stations (ITRF2020 {itrf}, RFC {rfc}, pypride {old}); mount {}, thermal {}, gravity {}, PSD {}, >1 solution {}",
        st.len(),
        count(&|s| s.mount.is_some()),
        count(&|s| s.thermal.is_some()),
        count(&|s| s.gravity.is_some()),
        count(&|s| !s.psd.is_empty()),
        count(&|s| s.solutions.len() > 1),
    );
    assert_eq!((itrf, rfc, old), (160, 61, 17));
    assert_eq!(itrf + rfc + old, st.len());
    assert_eq!(count(&|s| !s.psd.is_empty()), 14);
    assert_eq!(count(&|s| s.gravity.is_some()), 13);
    assert!(st.iter().all(|s| !s.provenance.is_empty() && s.ocean_loading.is_none()));
    // every ITRF and RFC station has a mount and an axis offset
    assert!(
        st.iter()
            .filter(|s| !s.provenance.starts_with("pypride"))
            .all(|s| s.mount.is_some() && s.axis_offset.is_some())
    );

    // names, IVS codes, VEX-style aliases, DSN numbers: exact but case-insensitive
    for (key, name) in [
        ("ONSALA60", "ONSALA60"),
        ("onsala60", "ONSALA60"),
        ("On", "ONSALA60"),
        ("Wz", "WETTZELL"),
        ("Ef", "EFLSBERG"),
        ("Eb", "EFLSBERG"),
        ("Hh", "HARTRAO"),
        ("HART", "HARTRAO"),
        ("Kk", "KOKEE"),
        ("VLBA_PT", "PIETOWN"),
        ("PT-VLBA", "PIETOWN"),
        ("DSS43", "TIDBIN64"),
        ("Wb", "WSTRBORK"),
        ("Jb", "JODRELL2"),
        ("IRBENE", "IRBENE32"),
        ("T6", "TIANMA65"),
        ("SHANGHAI", "SESHAN25"),
        ("NNO", "NWNORCIA"),
        ("NRAO85 3", "NRAO85_3"),
        ("VLBA85_3", "NRAO85_3"),
        ("Tr", "TORUN"),
        ("Ys", "YEBES40M"),
        ("Mc", "MEDICINA"),
        ("Bd", "BADARY"),
        ("Sv", "SVETLOE"),
        ("Zc", "ZELENCHK"),
        ("MIYUN50", "BEIJING"),
        ("CEB", "CEBREROS"),
        ("Ir", "IRBENE32"),
        // SCHED's station names of the AuScope antennas, the IVS name and code of Yamaguchi
        ("KATHERIN", "KATH12M"),
        ("YARRAGAD", "YARRA12M"),
        ("YAMAGUCH", "YAMAGU32"),
        ("Ym", "YAMAGU32"),
        ("GBTS", "NRAO_140"),
    ] {
        assert_eq!(cat.get(key).unwrap().name, name, "{key}");
    }
    // no substring matching (pypride matched DSS65 inside DSS65A, YEBES inside YEBES40M)
    assert!(cat.get("ONSALA").is_err() && cat.get("YEBES4").is_err() && cat.get("").is_err());
    assert_ne!(cat.get("DSS65").unwrap().solutions[0].pos, cat.get("DSS65A").unwrap().solutions[0].pos);
    assert_ne!(cat.get("YEBES").unwrap().name, cat.get("YEBES40M").unwrap().name);

    // mounts and axis offsets of antennas that pypride got wrong or lacked (notes B7)
    let ao = |n: &str| (cat.get(n).unwrap().mount.unwrap(), cat.get(n).unwrap().axis_offset.unwrap());
    assert_eq!(ao("HARTRAO"), (Mount::Equatorial, 6.6945));
    assert_eq!(ao("HOBART26"), (Mount::XyEast, 8.1905));
    assert_eq!(ao("WSTRBORK"), (Mount::Equatorial, 4.95));
    assert_eq!(ao("JODRELL2"), (Mount::AzEl, 0.458));
    assert_eq!(ao("RICHMOND").0, Mount::Richmond);
    assert_eq!(ao("GILCREEK").0, Mount::XyNorth);
    assert_eq!(ao("PIETOWN"), (Mount::AzEl, 2.1375));
    // the RFC lists Yamaguchi as YAMAGUCH, which is an alias here: aliases come before the antenna tables
    assert_eq!(ao("YAMAGU32"), (Mount::AzEl, 0.0));
    // the arrays of the two PRIDE papers have valid coordinates, mounts and axis offsets at their epochs:
    // EM081c (2011-03-28, Duev+ 2012) and GR035 (2013-12-28/29, Duev+ 2016, uplinks NNO, DSS-63, DSS-14)
    let em081c = ["On", "Wz", "Mc", "Ma", "Ys", "Mh", "Sv", "Zc", "Hh", "Sc"];
    let gr035 = [
        "Bd", "Ys", "Pt", "Ur", "Sh", "Km", "Hh", "Ww", "Ho", "Ke", "Yg", "Kk", "Zc", "Sv", "On", "Wz", "Mc", "Nt",
        "Mh", "Ef", "T6", "Br", "Fd", "Hn", "Kp", "La", "Mk", "Nl", "Ov", "Sc", "NWNORCIA", "DSS63", "DSS14",
    ];
    for (date, array) in [("2011-03-28", &em081c[..]), ("2013-12-29", &gr035[..])] {
        for code in array {
            let s = cat.get(code).unwrap_or_else(|e| panic!("{code}: {e}"));
            assert!(
                s.itrs_position(epoch(date)).is_ok() && s.mount.is_some() && s.axis_offset.is_some(),
                "{code} = {} at {date}",
                s.name
            );
        }
    }
    // insertions that clash are refused
    let mut cat = cat;
    let dup = cat.get("Ef").unwrap().clone();
    assert!(cat.insert(dup).is_err());
    assert!(cat.add_alias("EFLSBERG", "On").is_err());
    cat.add_alias("EFLSBERG", "Effelsberg").unwrap();
    assert_eq!(cat.get("EFFELSBERG").unwrap().name, "EFLSBERG");
}

/// ITRF2020-u2024 positions of 44 stations (the well-known ones, all 14 with post-seismic models,
/// all with > 2 solutions) at 7 dates from 1995 to 2026 against an independent Python reading of
/// the raw SSC and PSD files (numpy + ERFA). Tolerance 1e-8 m: the inputs have 1e-4 m digits and
/// both sides do the same few flops in f64 on 6.4e6 m numbers (ulp 1e-9 m); the PSD part (up to
/// 1.7 m at Mizusawa) goes through different geodetic-rotation code.
#[test]
fn itrf2020_positions_vs_python() {
    let fx = fixture("itrf_positions.json");
    let cat = StationCatalog::builtin().unwrap();
    let (mut worst, mut n, mut max_psd): (f64, usize, f64) = (0.0, 0, 0.0);
    for p in fx["positions"].as_array().unwrap() {
        let st = cat.get(p["station"].as_str().unwrap()).unwrap();
        let tt = Epoch::<Tt>::from_mjd(f(&p["mjd"]));
        let err = (st.itrs_position(tt).unwrap() - vec3(&p["xyz"])).norm();
        assert!(err < 1e-8, "{} {}: {err:e} m", st.name, p["date"]);
        worst = worst.max(err);
        max_psd = max_psd.max(f(&p["psd_mm"]));
        n += 1;
    }
    eprintln!("ITRF2020 positions vs python: {n} values, max {worst:.1e} m (largest PSD {max_psd:.0} mm)");
    assert!(n >= 290 && max_psd > 1000.0);
    // dates that no ITRF solution covers (gaps after earthquakes, before/after the data span)
    let invalid = fx["invalid"].as_array().unwrap();
    assert!(invalid.len() >= 10);
    for p in invalid {
        let st = cat.get(p["station"].as_str().unwrap()).unwrap();
        assert!(st.itrs_position(Epoch::from_mjd(f(&p["mjd"]))).is_err(), "{} {}", st.name, p["date"]);
    }

    // spot checks that the discontinuities and PSD are really in: Tsukuba across Tohoku 2011
    let ts = cat.get("TSUKUB32").unwrap();
    let jump = (ts.itrs_position(epoch("2011-03-12")).unwrap() - ts.itrs_position(epoch("2011-03-10")).unwrap()).norm();
    assert!(jump > 0.3, "coseismic + early postseismic offset {jump} m");
    assert_eq!(cat.get("EFLSBERG").unwrap().solutions.len(), 2);
    // velocities are per second: Onsala moves 2.3 cm/yr
    let v = cat.get("ONSALA60").unwrap().itrs_state(epoch("2013-12-29")).unwrap().vel;
    assert!((v.norm() * 365.25 * 86_400.0 - 0.0231).abs() < 5e-4);
}

/// The RFC fallback stations were aligned to ITRF2020 offline (tools/oracle/station_build_data.py):
/// the fixture records the fit (36 stations) and its leave-one-out accuracy. This guards the
/// numbers quoted in the documentation and checks one transformed station end to end.
#[test]
fn rfc_fallback_alignment() {
    let fx = fixture("rfc_alignment.json");
    eprintln!(
        "RFC 2026c -> ITRF2020-u2024: {} stations, rms {:.1} mm; T = {:?} mm, Tdot = {:?} mm/yr; leave-one-out median {:.1} mm, \
         90 % {:.1} mm (raw catalogue difference: median {:.0} mm, 90 % {:.0} mm)",
        fx["n_used"],
        f(&fx["rms_mm"]),
        fx["T_mm"],
        fx["Tdot_mm_yr"],
        f(&fx["loo_median_mm"]),
        f(&fx["loo_p90_mm"]),
        f(&fx["raw_median_mm"]),
        f(&fx["raw_p90_mm"]),
    );
    assert!(f(&fx["loo_median_mm"]) < 10.0 && f(&fx["raw_median_mm"]) > 50.0);
    // Torun end to end: raw rfc_2026c.sta/.vel values [mm, mm/yr at 2000.0] through the recorded
    // similarity must give the embedded coordinates (file precision 0.01 mm)
    let raw_p = Vec3::new(3_638_558_472.65, 1_221_969_784.71, 5_077_036_770.39) * 1e-3;
    let raw_v = Vec3::new(-19.10, 15.98, 4.36) * 1e-3;
    let par = |k: &str, unit: f64| -> Vec<f64> {
        fx[k].as_array().map(|a| a.iter().map(|x| f(x) * unit).collect()).unwrap_or_else(|| vec![f(&fx[k]) * unit])
    };
    let similarity = |t: &[f64], d: f64, r: &[f64], x: Vec3| {
        Vec3::new(
            t[0] + d * x.x + r[1] * x.z - r[2] * x.y,
            t[1] + d * x.y - r[0] * x.z + r[2] * x.x,
            t[2] + d * x.z + r[0] * x.y - r[1] * x.x,
        )
    };
    let dp = similarity(&par("T_mm", 1e-3), par("D_ppb", 1e-9)[0], &par("R_mas", MAS), raw_p);
    let dv = similarity(&par("Tdot_mm_yr", 1e-3), par("Ddot_ppb_yr", 1e-9)[0], &par("Rdot_mas_yr", MAS), raw_p);
    let cat = StationCatalog::builtin().unwrap();
    let tr = cat.get("TORUN").unwrap();
    assert!(tr.provenance.contains("aligned to ITRF2020-u2024"));
    let (ep, ev) =
        ((tr.solutions[0].pos - raw_p - dp).norm(), (tr.solutions[0].vel * (365.25 * 86_400.0) - raw_v - dv).norm());
    eprintln!(
        "Torun: shift {:.1} mm, velocity change {:.2} mm/yr; embedded vs recomputed {ep:.1e} m, {ev:.1e} m/yr",
        dp.norm() * 1e3,
        dv.norm() * 1e3
    );
    assert!(ep < 2e-5 && ev < 2e-5);
    assert!(dp.norm() > 0.005 && dv.z > 0.003);
}

/// ITRF93 to ITRF2020, with the signs of the published table: three antennas of DSN 810-005
/// module 301 Rev. P, Table 2 (ITRF93 at 2003.0, with the plate motion of their complex), one per
/// complex, that ITRF2020 has as well. Transformed they are 34 to 64 mm from the catalogue; with
/// the correction applied the other way round, 114 to 243 mm. The rates likewise: 4 to 5 mm/yr
/// from the ITRF2020 velocities (the DSN plate motion is a model), 6.5 to 17 mm/yr the wrong way.
#[test]
fn itrf93_to_itrf2020_on_dsn_antennas() {
    let cat = StationCatalog::builtin().unwrap();
    let t = epoch("2003-01-01");
    for (name, x, v) in [
        ("DSS26", [-2_354_890.797, -4_647_166.328, 3_668_871.755], [-0.0180, 0.0065, -0.0038]),
        ("TIDBIN64", [-4_460_894.917, 2_682_361.507, -3_674_748.152], [-0.0335, -0.0041, 0.0392]),
        ("DSS56", [4_849_421.679, -360_549.659, 4_114_646.987], [-0.0100, 0.0242, 0.0156]),
    ] {
        let itrf93 = State { pos: Vec3::from(x), vel: Vec3::from(v) / YEAR };
        let itrf2020 = itrf93_to_itrf2020(itrf93, t);
        let truth = cat.get(name).unwrap().itrs_state(t).unwrap();
        let wrong = State { pos: itrf93.pos * 2.0 - itrf2020.pos, vel: itrf93.vel * 2.0 - itrf2020.vel };
        let off = |s: State| ((s.pos - truth.pos).norm(), (s.vel - truth.vel).norm() * YEAR);
        let ((right, right_rate), (wrong, wrong_rate)) = (off(itrf2020), off(wrong));
        eprintln!(
            "{name}: 810-005 in ITRF2020 minus the catalogue {:.1} mm, {:.1} mm/yr (wrong sign {:.1} mm, {:.1} mm/yr)",
            right * 1e3,
            right_rate * 1e3,
            wrong * 1e3,
            wrong_rate * 1e3
        );
        assert!(right < 0.07 && wrong > 0.11, "{name}: {right} m, wrong sign {wrong} m");
        assert!(right_rate < 0.0055 && wrong_rate > 0.006, "{name}: {right_rate} m/yr, wrong sign {wrong_rate} m/yr");
        // the velocity is the derivative of the position: the same antenna a year on
        let later = itrf93_to_itrf2020(State { pos: itrf93.pos + itrf93.vel * YEAR, ..itrf93 }, t + YEAR);
        assert!((later.pos - itrf2020.pos - itrf2020.vel * YEAR).norm() < 1e-9);
    }
}

/// `legacy_site_epoch_2000`: pypride propagated every glo.sit row from 2000.0 although the
/// ITRF2000-era rows are at 1997.0. Quantified on the full legacy catalogue against ITRF2020 at
/// the epoch of GR035 (2013-12-29) for the stations with ITRF2000/2005d coordinates.
#[test]
fn legacy_site_epoch() {
    let fx = fixture("itrf_positions.json");
    let truth = fx["all_2013_12_29"].as_object().unwrap();
    let tt = epoch("2013-12-29");
    let (sit, vel) = (test_data("glo.sit"), test_data("glo.vel"));
    let correct = StationCatalog::from_stations(legacy::parse_stations(&sit, &vel, false).unwrap()).unwrap();
    let legacy = StationCatalog::from_stations(legacy::parse_stations(&sit, &vel, true).unwrap()).unwrap();
    assert_eq!(correct.stations().len(), 212); // 213 names, one without a velocity

    let (mut good, mut bad, mut shift) = (Vec::new(), Vec::new(), Vec::new());
    for (name, xyz) in truth {
        let (Ok(c), Ok(l)) = (correct.get(name), legacy.get(name)) else { continue };
        if !c.provenance.contains("itrf2000.sit") {
            continue;
        }
        let (pc, pl) = (c.itrs_position(tt).unwrap(), l.itrs_position(tt).unwrap());
        good.push((pc - vec3(xyz)).norm());
        bad.push((pl - vec3(xyz)).norm());
        shift.push((pl - pc).norm());
    }
    let median = |v: &mut Vec<f64>| {
        v.sort_by(f64::total_cmp);
        v[v.len() / 2]
    };
    let (n, max_shift) = (good.len(), shift.iter().cloned().fold(0.0, f64::max));
    let (g, b, s) = (median(&mut good), median(&mut bad), median(&mut shift));
    eprintln!(
        "legacy_site_epoch_2000 ({n} itrf2000.sit stations at 2013-12-29): |glo.sit - ITRF2020| median {:.1} cm with per-row epochs, \
         {:.1} cm with epoch 2000.0; the switch moves stations by {:.1} cm (median), {:.1} cm (max)",
        g * 100.0,
        b * 100.0,
        s * 100.0,
        max_shift * 100.0
    );
    assert!(n >= 30);
    assert!(g < 0.04 && b > 0.06 && b < 0.15, "{g} {b}");
    assert!(s > 0.04 && s < 0.10 && max_shift > 0.15);
    // pypride used only the first row of a name; the per-row loader keeps episodic solutions
    assert_eq!(legacy.get("GILCREEK").unwrap().solutions.len(), 1);
    assert_eq!(correct.get("GILCREEK").unwrap().solutions.len(), 2);

    // the legacy antenna-info and BLQ files load with the same parsers
    let mut cat = correct;
    let ai = doppio_station::ivs::parse_antenna_info(&test_data("legacy_antenna-info.txt")).unwrap();
    assert_eq!(ai.len(), 192);
    assert!(cat.apply_antenna_info(&ai, "pypride antenna-info") > 100);
    assert_eq!(cat.get("WSTRBORK").unwrap().axis_offset, Some(0.0)); // the legacy dummy (true value 4.95 m)
    assert_eq!(cat.apply_blq(&test_data("tpxo72_sample.blq")).unwrap(), 20);
    assert_eq!(cat.get("ONSALA60").unwrap().ocean_loading.as_ref().unwrap().amp[0][0], 0.00351);
}

/// Gross consistency of the embedded catalogue with the (independent, ITRF2000-era) pypride
/// catalogue: every station present in both is at the same place to within metres, so no antenna
/// was given another antenna's coordinates by the CDP/DOMES/name matching. Differences of
/// 0.5-4 m are real: earthquakes (Tsukuba, Mizusawa, Kashima, Concepcion), decades of
/// extrapolation for the mobile sites of the 1980s, and bad hand-added legacy rows (KVN, Hart15m,
/// Kunming). Two names differ grossly, both understood: the first KATH12M row of glo.sit is 245 m
/// off (notes B1), and `SHANGHAI` is here the EVN/VEX name of the Sheshan 25-m antenna, while
/// glo.sit also lists an unrelated old Shanghai site 24 km away under that name.
#[test]
fn builtin_vs_legacy_names() {
    let cat = StationCatalog::builtin().unwrap();
    let old = legacy::parse_stations(&test_data("glo.sit"), &test_data("glo.vel"), false).unwrap();
    let tt = epoch("2013-12-29");
    let (mut n, mut metres, mut far) = (0, 0, Vec::new());
    for o in &old {
        let (Ok(new), Ok(po)) = (cat.get(&o.name), o.itrs_position(tt)) else { continue };
        let Ok(pn) = new.itrs_position(tt) else { continue };
        if new.provenance.starts_with("pypride") {
            continue; // the same rows
        }
        n += 1;
        let d = (pn - po).norm();
        metres += (d > 0.5) as usize;
        if d > 5.0 {
            far.push(o.name.as_str());
        }
    }
    eprintln!(
        "builtin vs pypride glo.sit at 2013-12-29: {n} common stations, {metres} differ by > 0.5 m, grossly: {far:?}"
    );
    assert!(n > 150 && metres < 40);
    assert_eq!(far, ["KATH12M", "SHANGHAI"]);
}

/// What the legacy catalogue meant for the two PRIDE papers: station positions exactly as
/// pypride used them (glo.sit propagated from 2000.0, first row of each name) against the
/// embedded ITRF2020 catalogue at the experiment epochs, and the resulting baseline-vector errors
/// (a baseline error of 10 cm is 0.33 ns of delay, or 3.4 mas x 0.044 rad = 0.15 mas of
/// phase-referenced position on a 6000 km baseline for a 2.5 deg calibrator separation).
#[test]
fn legacy_catalogue_at_paper_epochs() {
    let new = StationCatalog::builtin().unwrap();
    let old = StationCatalog::from_stations(
        legacy::parse_stations(&test_data("glo.sit"), &test_data("glo.vel"), true).unwrap(),
    )
    .unwrap();
    let arrays: [(&str, &str, &[&str]); 2] = [
        (
            "EM081c",
            "2011-03-28",
            &[
                "ONSALA60", "WETTZELL", "MEDICINA", "MATERA", "YEBES40M", "METSAHOV", "SVETLOE", "ZELENCHK", "HARTRAO",
                "SC-VLBA",
            ],
        ),
        (
            "GR035",
            "2013-12-29",
            // the 26 stations of Fig. 7 of Duev et al. (2016), without Wb and Hi (whose embedded
            // coordinates are the glo.sit rows themselves)
            &[
                "HN-VLBA", "CEDUNA", "NL-VLBA", "PIETOWN", "BADARY", "HART15M", "WARK12M", "HARTRAO", "FD-VLBA",
                "HOBART26", "BR-VLBA", "HOBART12", "YEBES40M", "ZELENCHK", "WETTZELL", "ONSALA60", "KATH12M",
                "TIANMA65", "SVETLOE", "MK-VLBA", "URUMQI", "KP-VLBA", "SC-VLBA", "OV-VLBA",
            ],
        ),
    ];
    for (label, date, names) in arrays {
        let tt = epoch(date);
        let err: Vec<Vec3> = names
            .iter()
            .map(|n| old.get(n).unwrap().itrs_position(tt).unwrap() - new.get(n).unwrap().itrs_position(tt).unwrap())
            .collect();
        let station: Vec<String> =
            names.iter().zip(&err).map(|(n, e)| format!("{n} {:.0}", e.norm() * 100.0)).collect();
        let mut baseline: Vec<f64> = Vec::new();
        for i in 0..err.len() {
            for j in 0..i {
                baseline.push((err[i] - err[j]).norm());
            }
        }
        baseline.sort_by(f64::total_cmp);
        let (median, max) = (baseline[baseline.len() / 2], baseline[baseline.len() - 1]);
        eprintln!("{label} {date}: |pypride - ITRF2020| per station [cm]: {}", station.join(", "));
        eprintln!(
            "  baseline-vector error: median {:.1} cm, max {:.1} cm ({:.2} ns)",
            median * 100.0,
            max * 100.0,
            max / 299_792_458.0 * 1e9
        );
        assert!(median > 0.02 && median < 0.5, "{median}");
    }
}
