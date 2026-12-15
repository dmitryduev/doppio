//! Troposphere against independent oracles: the IERS Conventions (2010) reference test cases, the
//! worked examples of the TU Wien routines, an independent Python implementation of VMF3 / GPT3
//! written from the MATLAB references (`tools/oracle/media_tropo.py`), and real TU Wien site files.

mod common;

use std::f64::consts::FRAC_PI_2;

use common::{close, close_rel, fixture, num, text};
use doppio_core::constants::C;
use doppio_core::{Epoch, Error, Utc};
use doppio_media::mapping::{gradient_mf, mf_vmf1, mf_vmf1_ht, mf_vmf3, mf_vmf3_ht};
use doppio_media::troposphere::{TropoModel, TropoSource, troposphere};
use doppio_media::vmf_grid::{GridSite, parse_orography};
use doppio_media::vmf_site::{VmfKind, VmfSite};
use doppio_media::zenith::{askne_nordius_zwd, saastamoinen_zhd};
use doppio_media::{AzEl, Geodetic, Gpt3Grid};

fn gpt3_grid() -> Gpt3Grid {
    Gpt3Grid::parse(&text("gpt3_5.grd.gz")).unwrap()
}

fn v3gr() -> VmfSite {
    VmfSite::parse_vmf3(&text("2013362.v3gr_r")).unwrap()
}

/// The IERS reference routines print their test results to ~19 digits from a double-precision run;
/// a port in the same arithmetic must agree to a few ulp.
const IERS_TOL: f64 = 1e-13;

#[test]
fn iers_mapping_functions() {
    let f = fixture("tropo");
    let c = &f["iers"]["VMF1"][0];
    let (i, o) = (&c["in"], &c["out"]);
    let (h, w) = mf_vmf1(num(i, "AH"), num(i, "AW"), num(i, "DMJD"), num(i, "DLAT_rad"), FRAC_PI_2 - num(i, "ZD_rad"));
    close_rel(h, num(o, "VMF1H"), IERS_TOL, "VMF1 hydrostatic");
    close_rel(w, num(o, "VMF1W"), IERS_TOL, "VMF1 wet");

    let c = &f["iers"]["VMF1_HT"][0];
    let (i, o) = (&c["in"], &c["out"]);
    let el = FRAC_PI_2 - num(i, "ZD_rad");
    let (h, w) = mf_vmf1_ht(num(i, "AH"), num(i, "AW"), num(i, "DMJD"), num(i, "DLAT_rad"), num(i, "HT_m"), el);
    close_rel(h, num(o, "VMF1H"), IERS_TOL, "VMF1_HT hydrostatic");
    close_rel(w, num(o, "VMF1W"), IERS_TOL, "VMF1_HT wet");
}

#[test]
fn iers_gradient_mapping() {
    // APG.F maps its a-priori gradients with the Chen & Herring function and C = 0.0031; given its
    // GRN / GRE outputs, the asymmetric delay D checks our gradient mapping and azimuth convention.
    // APG.F writes the constant as a single-precision literal (0.0031 without D0), which shifts D
    // by 1e-10 relative: with that same constant the agreement is at the ulp level.
    let f = fixture("tropo");
    let c = &f["iers"]["APG"][0];
    let (i, o) = (&c["in"], &c["out"]);
    let (az, el) = (num(i, "AZ_rad"), num(i, "EL_rad"));
    let asym = |c: f64| gradient_mf(el, c).0 * (num(o, "GRN_mm") * az.cos() + num(o, "GRE_mm") * az.sin()) / 1000.0;
    close_rel(asym(0.0031_f32 as f64), num(o, "D_m"), IERS_TOL, "APG asymmetric delay (single-precision C)");
    close_rel(asym(doppio_media::mapping::GRADIENT_C_HYDROSTATIC), num(o, "D_m"), 2e-10, "APG asymmetric delay");
}

#[test]
fn iers_gpt2_through_the_gpt3_evaluator() {
    // GPT2 and GPT3 share the grid layout (first 34 columns), the bilinear stencil, the height
    // reduction and the seasonal fit. Feeding the IERS gpt2_5.grd (padded with zero columns) to the
    // GPT3 evaluator must therefore reproduce the IERS GPT2 example 1 for p, T, dT, ah, aw, undu.
    // The only difference is the seasonal phase: GPT2 counts days from J2000.0, GPT3 the day of year.
    // The two coincide when doy = (mjd - 51544.5) mod 365.25: the reference epoch MJD 56141.0 has
    // phase 213.5 d, which is day-of-year 213.5 of 2012 = MJD 56139.5.
    let f = fixture("tropo");
    let c = &f["iers"]["GPT2"][0];
    let (i, o) = (&c["in"], &c["out"]);
    assert_eq!(num(i, "it"), 0.0);
    let padded: String = text("gpt2_5.grd.gz")
        .lines()
        .map(|l| if l.starts_with('%') { format!("{l}\n") } else { format!("{l}{}\n", " 0".repeat(30)) })
        .collect();
    let grid = Gpt3Grid::parse(&padded).unwrap();
    let phase = (num(i, "dmjd") - 51544.5).rem_euclid(365.25);
    assert_eq!(phase, 213.5);
    let site = Geodetic {
        lat: num(i, "dlat_deg").to_radians(),
        lon: num(i, "dlon_deg").to_radians(),
        height: num(i, "hell_m"),
    };
    let g = grid.eval(56139.5, &site);
    // the reference prints rounded values: half a unit of the last printed digit
    close(g.pressure / 100.0, num(o, "p_hPa"), 0.005, "GPT2 p");
    close(g.temperature - 273.15, num(o, "T_C"), 0.005, "GPT2 T");
    close(g.lapse_rate * 1000.0, num(o, "dT_deg_per_km"), 0.005, "GPT2 dT");
    close(g.ah, num(o, "ah"), 5e-8, "GPT2 ah");
    close(g.aw, num(o, "aw"), 5e-8, "GPT2 aw");
    close(g.undulation, num(o, "undu_m"), 0.005, "GPT2 undulation");
    // GPT2 interpolates the specific humidity and converts afterwards; GPT3 converts at each node
    // (with lambda = 0 here). Same physics, different order: agreement to 0.02 hPa, not to the digit.
    close(g.wvp / 100.0, num(o, "e_hPa"), 0.02, "GPT2 e");
}

#[test]
fn documented_examples() {
    let f = fixture("tropo");
    let d = &f["documented"];
    let s = &d["saasthyd"];
    // printed to 0.1 mm in the routine headers
    close(
        saastamoinen_zhd(num(s, "p_hPa") * 100.0, num(s, "lat_deg").to_radians(), num(s, "h_m")),
        num(s, "zhd_m"),
        5e-5,
        "saasthyd",
    );
    let a = &d["asknewet"];
    close(
        askne_nordius_zwd(num(a, "e_hPa") * 100.0, num(a, "Tm_K"), num(a, "lambda")),
        num(a, "zwd_m"),
        5e-5,
        "asknewet",
    );

    // VMF1 table computed independently from the formulas (notes sect. 6), printed to 9 decimals
    let v = &d["vmf1_notes"];
    let (ah, aw, mjd, lat) = (num(v, "ah"), num(v, "aw"), num(v, "mjd"), num(v, "lat_deg").to_radians());
    for row in v["rows"].as_array().unwrap() {
        let r: Vec<f64> = row.as_array().unwrap().iter().map(|x| x.as_f64().unwrap()).collect();
        let el = r[0].to_radians();
        let (h, w) = mf_vmf1(ah, aw, mjd, lat, el);
        close(h, r[1], 1e-9, "VMF1 mfh");
        close(w, r[2], 1e-9, "VMF1 mfw");
        close_rel((num(v, "zhd_m") * h + num(v, "zwd_m") * w) / C, r[3], 1e-6, "VMF1 slant delay");
        close(mf_vmf1_ht(ah, aw, mjd, lat, 1000.0, el).0, r[4], 1e-9, "VMF1_HT mfh");
    }
    let s = &v["south"];
    let (h, w) = mf_vmf1(ah, aw, mjd, num(s, "lat_deg").to_radians(), num(s, "el_deg").to_radians());
    close(h, num(s, "mfh"), 1e-9, "VMF1 south mfh");
    close(w, num(s, "mfw"), 1e-9, "VMF1 south mfw");
}

#[test]
fn vmf3_against_independent_implementation() {
    // Oracle: Python from vmf3.m (MATLAB tables to 17 digits, scipy Legendre functions); Rust: port of
    // vmf3.f90 (tables rounded to 15 digits, recurrences). The table rounding alone limits agreement
    // to ~1e-13 in b and c; 1e-11 relative on the mapping factors (3e-10 m of slant delay) is ample.
    let f = fixture("tropo");
    let cases = f["vmf3"].as_array().unwrap();
    assert_eq!(cases.len(), 40);
    let mut worst: f64 = 0.0;
    for c in cases {
        let (ah, aw, mjd, lat, lon) = (num(c, "ah"), num(c, "aw"), num(c, "mjd"), num(c, "lat"), num(c, "lon"));
        let el = FRAC_PI_2 - num(c, "zd");
        let (h, w) = mf_vmf3(ah, aw, mjd, lat, lon, el);
        let (hh, wh) = mf_vmf3_ht(ah, aw, mjd, lat, lon, num(c, "h_ell"), el);
        close_rel(h, num(c, "mfh"), 1e-11, "VMF3 mfh");
        close_rel(w, num(c, "mfw"), 1e-11, "VMF3 mfw");
        close_rel(hh, num(c, "mfh_ht"), 1e-11, "VMF3_HT mfh");
        assert_eq!(w, wh);
        worst = worst.max((h / num(c, "mfh") - 1.0).abs()).max((w / num(c, "mfw") - 1.0).abs());
    }
    eprintln!("VMF3 vs oracle: worst relative difference {worst:.2e}");
}

#[test]
fn vmf3_is_close_to_vmf1() {
    // Plausibility, independent of any shared code or table: with the same `a`, VMF1 and VMF3 are two
    // separately derived closures of the same ray-traced mapping. Their b, c differ, so at 5 deg the
    // factors differ by up to a few 1e-3 (the `a` of each product absorbs most of that); a transcription
    // error in the degree-12 tables would show up as a percent-level difference.
    for &(lat, lon) in &[(57.4f64, 11.9f64), (-25.9, 27.7), (-42.8, 147.4), (35.4, -116.9), (0.0, 0.0), (78.9, 11.9)] {
        for mjd in [56654.0, 56800.0, 57000.0] {
            let (ah, aw) = (0.00123, 0.00055);
            let (h1, w1) = mf_vmf1(ah, aw, mjd, lat.to_radians(), 5f64.to_radians());
            let (h3, w3) = mf_vmf3(ah, aw, mjd, lat.to_radians(), lon.to_radians(), 5f64.to_radians());
            close_rel(h3, h1, 4e-3, "VMF3 vs VMF1 hydrostatic at 5 deg");
            close_rel(w3, w1, 2e-2, "VMF3 vs VMF1 wet at 5 deg");
            let (h1, _) = mf_vmf1(ah, aw, mjd, lat.to_radians(), 30f64.to_radians());
            let (h3, _) = mf_vmf3(ah, aw, mjd, lat.to_radians(), lon.to_radians(), 30f64.to_radians());
            close_rel(h3, h1, 3e-5, "VMF3 vs VMF1 hydrostatic at 30 deg");
        }
    }
}

#[test]
fn gpt3_against_independent_implementation() {
    // Oracle: transliteration of gpt3_5_fast.m reading the same grid. Same arithmetic in a different
    // order (weights, exp/pow), so agreement is a few ulp: 1e-12 relative, plus 1e-18 absolute for the
    // gradients (|G| ~ 1e-4 m, may pass near zero).
    let f = fixture("tropo");
    let grid = gpt3_grid();
    let cases = f["gpt3"].as_array().unwrap();
    assert_eq!(cases.len(), 40);
    for c in cases {
        let site = Geodetic { lat: num(c, "lat"), lon: num(c, "lon"), height: num(c, "h_ell") };
        let g = grid.eval(num(c, "mjd"), &site);
        let check = |got: f64, key: &str| close(got, num(c, key), 1e-12 * num(c, key).abs() + 1e-18, key);
        check(g.pressure / 100.0, "p_hPa");
        close(g.temperature - 273.15, num(c, "T_C"), 1e-11, "T_C"); // K -> deg C cancellation
        check(g.lapse_rate * 1000.0, "dT_K_per_km");
        check(g.tm, "Tm_K");
        check(g.wvp / 100.0, "e_hPa");
        check(g.ah, "ah");
        check(g.aw, "aw");
        check(g.lambda, "la");
        check(g.undulation, "undu_m");
        check(g.gn_h, "Gn_h_m");
        check(g.ge_h, "Ge_h_m");
        check(g.gn_w, "Gn_w_m");
        check(g.ge_w, "Ge_w_m");
    }
}

#[test]
fn real_site_files() {
    // VMF3 of 2013-12-28 plus the 00 h records of the next day: 263 stations, 5 epochs
    let both = text("2013362.vmf3_r") + &text("2013363.vmf3_r.00h");
    let v = VmfSite::parse_vmf3(&both).unwrap();
    assert_eq!((v.stations().len(), v.kind(), v.has_gradients()), (263, VmfKind::Vmf3, false));
    assert!(v.stations().iter().any(|s| s == "NWNORCIA"));
    // first record of the file: "AGGO 56654.00 0.00127196 0.00067019 2.2996 0.1646 1007.80 29.95 23.72"
    let s = v.sample("AGGO", 56654.0).unwrap();
    assert_eq!((s.zenith.ah, s.zenith.aw, s.zenith.zhd, s.zenith.zwd), (0.00127196, 0.00067019, 2.2996, 0.1646));
    close(s.meteo.pressure, 100780.0, 1e-9, "AGGO p");
    close(s.meteo.temperature, 29.95 + 273.15, 1e-12, "AGGO T");
    close(s.meteo.wvp, 2372.0, 1e-9, "AGGO e");
    // 18 h .. 24 h needs the next day; without it the epoch is out of range
    assert!(v.sample("ONSALA60", 56654.9).is_ok());
    let day = VmfSite::parse_vmf3(&text("2013362.vmf3_r")).unwrap();
    assert!(matches!(day.sample("ONSALA60", 56654.9), Err(Error::OutOfRange { .. })));
    // the interpolated value lies between the bracketing records and is their exact linear blend
    let (a, b, m) = (
        v.sample("ONSALA60", 56654.75).unwrap(),
        v.sample("ONSALA60", 56655.0).unwrap(),
        v.sample("ONSALA60", 56654.9).unwrap(),
    );
    close(m.zenith.zwd, a.zenith.zwd + 0.6 * (b.zenith.zwd - a.zenith.zwd), 1e-12, "linear blend");
    close(m.rate.zhd, (b.zenith.zhd - a.zenith.zhd) / 21600.0, 1e-18, "slope");

    // V3GR: same records plus gradients [mm]: "AGGO 56654.00 ... 0.314 -0.021 0.160 -0.127"
    let g = v3gr();
    assert!(g.has_gradients());
    let s = g.sample("AGGO", 56654.0).unwrap();
    let z = s.zenith;
    for (got, want) in [(z.gn_h, 0.314e-3), (z.ge_h, -0.021e-3), (z.gn_w, 0.160e-3), (z.ge_w, -0.127e-3)] {
        close(got, want, 1e-18, "V3GR gradient");
    }
    // legacy VMF1: "AIRA 56654.00 0.00124621 0.00048725 2.2349 0.0533 280.4 979.74 16.16 11.40 290.8"
    let v1 = VmfSite::parse_vmf1(&text("2013362.vmf1_r")).unwrap();
    assert_eq!((v1.stations().len(), v1.kind()), (115, VmfKind::Vmf1));
    let s = v1.sample("AIRA", 56654.0).unwrap();
    assert_eq!((s.zenith.ah, s.zenith.zhd, s.zenith.zwd), (0.00124621, 2.2349, 0.0533));
    close(s.meteo.pressure, 97974.0, 1e-9, "AIRA p");
    close(s.meteo.temperature, 16.16 + 273.15, 1e-12, "AIRA T");
    close(s.meteo.wvp, 1140.0, 1e-9, "AIRA e");
    // a VMF3 file is not a VMF1 file
    assert!(VmfSite::parse_vmf1(&text("2013362.v3gr_r")).is_err());
}

#[test]
fn saastamoinen_matches_ray_traced_zenith_delays() {
    // Physical cross-check on real data: the site-wise VMF3 zenith hydrostatic delays are ray-traced
    // through the ECMWF model, and the same records carry the pressure at the site. Saastamoinen's
    // formula applied to that pressure (with the station latitude and height of TU Wien's vlbi.ell)
    // must reproduce them to a few mm for every station (hydrostatic equilibrium; the residual is the
    // gravity model and the refractivity constant of the formula). A wrong unit, latitude sign or
    // height term would show as cm.
    let product = VmfSite::parse_vmf3(&text("2013362.vmf3_r")).unwrap();
    let ell = text("vlbi.ell");
    let (mut n, mut sum, mut sum2, mut worst): (usize, f64, f64, f64) = (0, 0.0, 0.0, 0.0);
    for line in ell.lines().filter(|l| l.len() > 8 && !l.starts_with(['%', '#', '!'])) {
        let v: Vec<f64> = line[8..].split_whitespace().take(3).map(|x| x.parse().unwrap()).collect();
        let Ok(s) = product.sample(&line[..8], 56654.5) else { continue };
        let d = saastamoinen_zhd(s.meteo.pressure, v[0].to_radians(), v[2]) - s.zenith.zhd;
        close(d, 0.0, 6e-3, "Saastamoinen vs ray-traced zhd");
        n += 1;
        sum += d;
        sum2 += d * d;
        worst = worst.max(d.abs());
    }
    assert!(n > 250, "{n}");
    let (mean, rms) = (sum / n as f64, (sum2 / n as f64).sqrt());
    eprintln!(
        "Saastamoinen(p) - VMF3 ray-traced zhd, {n} stations: mean {:.2} mm, rms {:.2} mm, worst {:.2} mm",
        mean * 1e3,
        rms * 1e3,
        worst * 1e3
    );
    // the offset is systematic (-0.11 %), consistent with a ray tracer using k1 = 77.689 K/hPa where
    // the Saastamoinen / Davis constant corresponds to 77.604
    assert!((-4e-3..-1.5e-3).contains(&mean), "{mean}");
}

#[test]
fn slant_delays_from_real_v3gr_file() {
    // Oracle: numpy.interp in time + the Python VMF3 + Chen & Herring, on the same file.
    // Tolerance 1e-9 m (3e-18 s): the Rust path goes through a single-f64 MJD (0.6 us resolution,
    // < 1e-10 m of zenith-delay drift at 10x mapping) and the 15-digit Fortran tables.
    let f = fixture("tropo");
    let product = v3gr();
    let model = TropoModel::Site(&product);
    for c in f["slant"].as_array().unwrap() {
        let site = Geodetic { lat: num(c, "lat"), lon: num(c, "lon"), height: num(c, "h_ell") };
        let station = c["station"].as_str().unwrap();
        let t = Epoch::<Utc>::from_mjd(num(c, "mjd"));
        let r = troposphere(&model, station, &site, t, &AzEl::new(num(c, "az"), num(c, "el"))).unwrap();
        assert_eq!(r.source, TropoSource::Site { kind: VmfKind::Vmf3, gradients: true });
        close(r.delay.hydrostatic * C, num(c, "hydrostatic_m"), 1e-9, "hydrostatic");
        close(r.delay.wet * C, num(c, "wet_m"), 1e-9, "wet");
        close(r.delay.gradient * C, num(c, "gradient_m"), 1e-9, "gradient");
        close(r.delay.total, r.delay.hydrostatic + r.delay.wet + r.delay.gradient, 1e-22, "total");
        close(r.meteo.pressure / 100.0, num(c, "p_hPa"), 1e-6, "p");
        close(r.meteo.temperature - 273.15, num(c, "T_C"), 1e-8, "T");
        close(r.meteo.wvp / 100.0, num(c, "e_hPa"), 1e-8, "e");
    }
}

#[test]
fn gpt3_chain_against_independent_implementation() {
    // The empirical fallback end to end (GPT3 -> Saastamoinen / Askne-Nordius -> VMF3 with height
    // correction -> gradients) against the same chain assembled in Python from the reference routines.
    // Same tolerance as for the site chain: 1e-9 m.
    let f = fixture("tropo");
    let grid = gpt3_grid();
    let cases = f["gpt3_chain"].as_array().unwrap();
    assert_eq!(cases.len(), 12);
    for c in cases {
        let site = Geodetic { lat: num(c, "lat"), lon: num(c, "lon"), height: num(c, "h_ell") };
        let t = Epoch::<Utc>::from_mjd(num(c, "mjd"));
        let r = troposphere(&TropoModel::Gpt3(&grid), "ANYWHERE", &site, t, &AzEl::new(num(c, "az"), num(c, "el")))
            .unwrap();
        assert_eq!(r.source, TropoSource::Gpt3 { gradients: true });
        close(r.zenith.zhd, num(c, "zhd_m"), 1e-10, "GPT3 zhd");
        close(r.zenith.zwd, num(c, "zwd_m"), 1e-10, "GPT3 zwd");
        close(r.delay.hydrostatic * C, num(c, "hydrostatic_m"), 1e-9, "GPT3 hydrostatic");
        close(r.delay.wet * C, num(c, "wet_m"), 1e-9, "GPT3 wet");
        close(r.delay.gradient * C, num(c, "gradient_m"), 1e-9, "GPT3 gradient");
    }
}

#[test]
fn legacy_vmf1_site_chain() {
    // The VMF1 site product through the entry point: the ALGOPARK record of 2013362.vmf1_r at
    // 56654.0 against the slant delays of the notes' table (printed to 7 digits).
    let f = fixture("tropo");
    let v = &f["documented"]["vmf1_notes"];
    let product = VmfSite::parse_vmf1(&text("2013362.vmf1_r")).unwrap();
    let site = Geodetic { lat: num(v, "lat_deg").to_radians(), lon: 281.9273f64.to_radians(), height: 224.01 };
    for row in v["rows"].as_array().unwrap() {
        let (el, want) = (row[0].as_f64().unwrap().to_radians(), row[3].as_f64().unwrap());
        let r = troposphere(
            &TropoModel::Site(&product),
            "ALGOPARK",
            &site,
            Epoch::from_mjd(num(v, "mjd")),
            &AzEl::new(0.0, el),
        )
        .unwrap();
        assert_eq!(r.source, TropoSource::Site { kind: VmfKind::Vmf1, gradients: false });
        assert_eq!((r.zenith.zhd, r.zenith.zwd, r.delay.gradient), (num(v, "zhd_m"), num(v, "zwd_m"), 0.0));
        close_rel(r.delay.total, want, 1e-6, "VMF1 site slant delay");
    }
}

#[test]
fn source_chain_is_explicit() {
    let product = v3gr();
    let grid = gpt3_grid();
    let t = Epoch::<Utc>::from_ymd(2013, 12, 28, 30_000.0);
    let dir = AzEl::new(1.0, 20f64.to_radians());
    // Pushchino is not in the TU Wien list
    let pushchino = Geodetic { lat: 54.82f64.to_radians(), lon: 37.63f64.to_radians(), height: 239.0 };
    assert!(matches!(
        troposphere(&TropoModel::Site(&product), "PUSHCHIN", &pushchino, t, &dir),
        Err(Error::Missing(_))
    ));
    let r = troposphere(&TropoModel::SiteOrGpt3(&product, &grid), "PUSHCHIN", &pushchino, t, &dir).unwrap();
    assert_eq!(r.source, TropoSource::Gpt3 { gradients: true });
    assert!(r.delay.total * C > 6.0 && r.delay.total * C < 8.0 && r.delay.gradient != 0.0, "{:?}", r.delay);
    // ... and behind a product without gradients (`.vmf3_r`) the fallback carries none either:
    // listed and unlisted stations are treated alike
    let plain = VmfSite::parse_vmf3(&text("2013362.vmf3_r")).unwrap();
    let r = troposphere(&TropoModel::SiteOrGpt3(&plain, &grid), "PUSHCHIN", &pushchino, t, &dir).unwrap();
    assert_eq!((r.source, r.delay.gradient, r.rate.gradient), (TropoSource::Gpt3 { gradients: false }, 0.0, 0.0));
    // a listed station uses the site product; outside the file's epochs it falls back, visibly
    let onsala = Geodetic { lat: 57.3958f64.to_radians(), lon: 11.9264f64.to_radians(), height: 59.3 };
    let chain = TropoModel::SiteOrGpt3(&product, &grid);
    let r = troposphere(&chain, "ONSALA60", &onsala, t, &dir).unwrap();
    assert_eq!(r.source, TropoSource::Site { kind: VmfKind::Vmf3, gradients: true });
    let later = Epoch::<Utc>::from_ymd(2013, 12, 30, 0.0);
    let fallback = TropoSource::Gpt3 { gradients: true };
    assert_eq!(troposphere(&chain, "ONSALA60", &onsala, later, &dir).unwrap().source, fallback);
    assert!(matches!(
        troposphere(&TropoModel::Site(&product), "ONSALA60", &onsala, later, &dir),
        Err(Error::OutOfRange { .. })
    ));
    // no troposphere at or below the horizon
    assert!(troposphere(&chain, "ONSALA60", &onsala, t, &AzEl::new(0.0, 0.0)).is_err());
    assert!(troposphere(&chain, "ONSALA60", &onsala, t, &AzEl::new(0.0, -0.1)).is_err());
}

/// The gridded product at a station, on a made-up grid whose answer is known in closed form: a
/// cell across the Greenwich meridian, four nodes at four heights that all hold the same pressure
/// and the same wet delay once brought to the station height, `ah` linear in latitude and longitude.
#[test]
fn gridded_product_at_a_station() {
    let site = Geodetic { lat: 40.3f64.to_radians(), lon: 359.8f64.to_radians(), height: 1500.0 };
    // (latitude, longitude, longitude counted on past 360, row, column, height, weight) of the nodes
    let nodes = [
        (40.5, 359.5, 359.5, 49, 359, 500.0, 0.8 * 0.7),
        (40.5, 0.5, 360.5, 49, 0, 900.0, 0.8 * 0.3),
        (39.5, 359.5, 359.5, 50, 359, 1300.0, 0.2 * 0.7),
        (39.5, 0.5, 360.5, 50, 0, 2100.0, 0.2 * 0.3),
    ];
    let mut orography = vec![0.0; 64800];
    for n in nodes {
        orography[n.3 * 360 + n.4] = n.5;
    }
    let north = [0.4, -0.2, 0.1, 0.9]; // hydrostatic north gradients of the nodes [mm]
    let file = |hour: u32, zwd: f64, gradients: bool| {
        let mut text = format!("! Version: 1.0\n! Epoch:              2013 12 28 {hour:02} 00  0.0\n");
        text += " 40.5  358.5  0.5  0.5  9.0  9.0  9.0  9.0  9.0  9.0\n 41.5  359.5  0.5  0.5  9.0  9.0\n"; // not ours
        for (k, n) in nodes.iter().enumerate() {
            // Berg (1948) and Saastamoinen, forwards: the pressure at the node that is 850 hPa at the station
            let pressure = 850e2 / (1.0 - 2.26e-5 * (site.height - n.5)).powf(5.225);
            let ah = 0.0012 + 1e-6 * (n.0 - 40.0) + 2e-6 * (n.2 - 359.5);
            let zhd = saastamoinen_zhd(pressure, site.lat, n.5);
            text += &format!(" {} {} {ah} 0.00055 {zhd} {}", n.0, n.1, zwd * ((site.height - n.5) / 2000.0).exp());
            text += &if gradients { format!(" {} 0.0 0.0 -1.0\n", north[k]) } else { "\n".into() };
        }
        Ok(text)
    };
    let grid = GridSite::new(&site, &orography, [file(18, 0.12, true), file(12, 0.24, true)]).unwrap();
    let mjd = 56654.625; // 15 UT, between the two epochs
    let s = grid.sample(mjd).unwrap();
    close(s.zenith.zhd, saastamoinen_zhd(850e2, site.lat, site.height), 1e-13, "zhd at the station height");
    close(s.zenith.zwd, 0.18, 1e-13, "zwd at the station height, half-way in time");
    close(s.rate.zwd, -0.12 / 21600.0, 1e-18, "its slope");
    close(s.zenith.ah, 0.0012 + 0.3e-6 + 2e-6 * 0.3, 1e-16, "bilinear ah across the meridian");
    let gn_h = nodes.iter().zip(north).map(|(n, g)| n.6 * g * 1e-3).sum::<f64>();
    close(s.zenith.gn_h, gn_h, 1e-16, "bilinear gradient, in metres");
    assert!(grid.has_gradients() && s.zenith.ge_w == -1e-3 && s.meteo.pressure.is_nan());

    // in the chain, behind a site product that lacks the station: mapped with the height
    // correction (ah is at zero height), gradients as the site product has them, GPT3 weather
    let (gpt3, t, dir) = (gpt3_grid(), Epoch::<Utc>::from_mjd(mjd), AzEl::new(0.3, 10f64.to_radians()));
    let with_gradients = v3gr();
    let r = troposphere(&TropoModel::SiteGridOrGpt3(&with_gradients, &grid, &gpt3), "NOWHERE", &site, t, &dir).unwrap();
    let (mh, mw) = mf_vmf3_ht(s.zenith.ah, s.zenith.aw, mjd, site.lat, site.lon, site.height, dir.el);
    assert_eq!(r.source, TropoSource::Grid { gradients: true });
    close_rel(r.delay.hydrostatic * C, s.zenith.zhd * mh, 1e-13, "hydrostatic slant delay");
    close_rel(r.delay.wet * C, s.zenith.zwd * mw, 1e-13, "wet slant delay");
    let climatology = troposphere(&TropoModel::Gpt3(&gpt3), "NOWHERE", &site, t, &dir).unwrap();
    assert!(r.delay.gradient != 0.0 && r.rate.wet != 0.0 && r.meteo == climatology.meteo);
    let plain = VmfSite::parse_vmf3(&text("2013362.vmf3_r")).unwrap();
    let r = troposphere(&TropoModel::SiteGridOrGpt3(&plain, &grid, &gpt3), "NOWHERE", &site, t, &dir).unwrap();
    assert_eq!((r.source, r.delay.gradient, r.rate.gradient), (TropoSource::Grid { gradients: false }, 0.0, 0.0));
    // a listed station keeps the site product; an epoch the grid files do not cover falls on to GPT3
    let chain = TropoModel::SiteGridOrGpt3(&with_gradients, &grid, &gpt3);
    let onsala = Geodetic { lat: 57.3958f64.to_radians(), lon: 11.9264f64.to_radians(), height: 59.3 };
    let listed = troposphere(&chain, "ONSALA60", &onsala, t, &dir).unwrap();
    assert_eq!(listed.source, TropoSource::Site { kind: VmfKind::Vmf3, gradients: true });
    let later = troposphere(&chain, "NOWHERE", &site, t.shift(43200.0), &dir).unwrap();
    assert_eq!(later.source, TropoSource::Gpt3 { gradients: true });

    // the product without gradients; a file that lacks a node, an orography of another grid
    let vmf3 = GridSite::new(&site, &orography, [file(18, 0.12, false), file(12, 0.24, false)]).unwrap();
    assert!(!vmf3.has_gradients() && vmf3.sample(mjd).unwrap().zenith.zhd == s.zenith.zhd);
    // A plain grid behind a V3GR site file would silently drop gradients for only some stations.
    let chain = TropoModel::SiteGridOrGpt3(&with_gradients, &vmf3, &gpt3);
    let e = troposphere(&chain, "NOWHERE", &site, t, &dir).unwrap_err().to_string();
    assert!(e.contains("V3GR grid"), "{e}");
    for bad in [
        file(19, 0.12, true),
        file(18, f64::NAN, true),
        file(18, 0.12, true).map(|text| text.replace("2013 12 28", "2013 12 32")),
    ] {
        assert!(GridSite::new(&site, &orography, [bad]).is_err());
    }
    let mut heights = "0 ".repeat(64799);
    heights.push_str("inf");
    assert!(parse_orography(&heights).is_err());
    for height in [f64::NAN, 50000.0, -2e6] {
        let bad = Geodetic { height, ..site };
        assert!(GridSite::new(&bad, &orography, [file(18, 0.12, true)]).is_err());
    }
    let cut = file(18, 0.12, true).map(|text| text.replace(" 39.5 0.5 ", " 38.5 0.5 "));
    let e = GridSite::new(&site, &orography, [cut]).unwrap_err().to_string();
    assert!(e.contains("39.5 deg north, 0.5 deg east"), "{e}");
    assert!(GridSite::new(&site, &orography[..2592], [file(18, 0.12, true)]).is_err());
    assert!(GridSite::new(&site, &orography, [file(18, 0.12, true), file(12, 0.24, false)]).is_err());
}

#[test]
fn gpt3_fallback_is_a_sane_climatology() {
    // GPT3 (climatology) against the NWM-based site product of the same day, all stations of the
    // fixture: the hydrostatic zenith delay within 8 cm (weather: +-35 hPa), the total slant delay at
    // 10 deg within 6 %. A unit or height-reduction error would be far outside these bounds (the
    // height reduction alone is 35 cm of zenith delay at Hartebeesthoek).
    let f = fixture("tropo");
    let product = v3gr();
    let grid = gpt3_grid();
    let (mut worst_z, mut worst_s): (f64, f64) = (0.0, 0.0);
    for c in f["slant"].as_array().unwrap() {
        let site = Geodetic { lat: num(c, "lat"), lon: num(c, "lon"), height: num(c, "h_ell") };
        let station = c["station"].as_str().unwrap();
        let t = Epoch::<Utc>::from_mjd(num(c, "mjd"));
        let dir = AzEl::new(num(c, "az"), 10f64.to_radians());
        let a = troposphere(&TropoModel::Site(&product), station, &site, t, &dir).unwrap();
        let b = troposphere(&TropoModel::Gpt3(&grid), station, &site, t, &dir).unwrap();
        worst_z = worst_z.max((a.zenith.zhd - b.zenith.zhd).abs());
        worst_s = worst_s.max((b.delay.total / a.delay.total - 1.0).abs());
        close(b.zenith.zhd, a.zenith.zhd, 0.08, "GPT3 vs site zhd");
        close_rel(b.delay.total, a.delay.total, 0.06, "GPT3 vs site slant delay at 10 deg");
        close(b.meteo.temperature, a.meteo.temperature, 15.0, "GPT3 vs site temperature");
    }
    eprintln!(
        "GPT3 vs VMF3 site, 2013-12-28: zhd within {:.1} mm, slant at 10 deg within {:.2} %",
        worst_z * 1e3,
        worst_s * 100.0
    );
}

#[test]
fn rate_is_the_derivative_of_the_delay() {
    // central difference of the model itself along the track, +-1 s (truncation ~1e-7 relative at
    // 12 deg elevation, round-off 1e-12).
    // Site product: exact up to the neglected seasonal drift of b, c (1e-7 relative).
    // GPT3: the neglected seasonal drift of the climatology shows at the 1e-4 level of the rate.
    let product = v3gr();
    let grid = gpt3_grid();
    let site = Geodetic { lat: -25.8897f64.to_radians(), lon: 27.6854f64.to_radians(), height: 1415.7 };
    let t = Epoch::<Utc>::from_ymd(2013, 12, 28, 40_000.0);
    // a setting source: 15 deg/h in elevation, some azimuth drift
    let dir = AzEl { az: 4.2, el: 12f64.to_radians(), az_rate: 3e-5, el_rate: -7.0e-5 };
    for (model, tol) in [(TropoModel::Site(&product), 1e-6), (TropoModel::Gpt3(&grid), 1e-3)] {
        let r = troposphere(&model, "HARTRAO", &site, t, &dir).unwrap();
        let at = |dt: f64| {
            let d = AzEl { az: dir.az + dir.az_rate * dt, el: dir.el + dir.el_rate * dt, ..dir };
            troposphere(&model, "HARTRAO", &site, t.shift(dt), &d).unwrap().delay
        };
        let (p, m) = (at(1.0), at(-1.0));
        close_rel(r.rate.hydrostatic, (p.hydrostatic - m.hydrostatic) / 2.0, tol, "hydrostatic rate");
        close_rel(r.rate.wet, (p.wet - m.wet) / 2.0, tol, "wet rate");
        close_rel(r.rate.gradient, (p.gradient - m.gradient) / 2.0, tol, "gradient rate");
        close_rel(r.rate.total, (p.total - m.total) / 2.0, tol, "total rate");
        // size and sign: a source setting through 12 deg at 14 deg/h lengthens the path by ~1e-11 s/s,
        // i.e. ~-90 mHz of Doppler at 8.4 GHz
        assert!(r.rate.total > 5e-12 && r.rate.total < 2e-11, "{:e}", r.rate.total);
    }
    // with a fixed direction only the time dependence of the zenith quantities is left (site
    // product): weather changing the zenith delays by cm per 6 h, i.e. up to ~1e-13 s/s at 11 deg
    let fixed = troposphere(&TropoModel::Site(&product), "HARTRAO", &site, t, &AzEl::new(4.2, 0.2)).unwrap();
    eprintln!(
        "HARTRAO, fixed direction at 11.5 deg: d(delay)/dt = {:.2e} s/s ({:.3} mHz at 8.4 GHz)",
        fixed.rate.total,
        -fixed.rate.total * 8.4e12
    );
    assert!(fixed.rate.total != 0.0 && fixed.rate.total.abs() < 1e-13);
}
