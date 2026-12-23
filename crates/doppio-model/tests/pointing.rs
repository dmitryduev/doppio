//! Pointing and uvw.

mod common;
use common::*;
use doppio_core::constants::{ARCSEC, AU, C};
use doppio_core::{Body, Epoch, Result, State, Tdb, Tt, Vec3, Worldline};
use doppio_model::mock::MockFixed;
use doppio_model::uvw::sky_basis;
use doppio_model::*;

/// Relativistic aberration against ERFA `ab` (Sun's potential switched off). Tolerance 4e-16:
/// rounding of unit-vector components.
#[test]
fn aberration_matches_erfa() {
    let doc = fixture("aberration.json");
    for case in doc["cases"].as_array().unwrap() {
        let got = aberrate(vec3(&case["p"]), vec3(&case["v"]));
        assert!((got - vec3(&case["apparent"])).norm() < 4e-16, "{case}");
    }
    // first order: displacement v_perp/c, 20.5" for the Earth's orbital speed
    let (p, v) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 29_780.0, 0.0));
    let shift = aberrate(p, v).cross(p).norm();
    assert!((shift / ARCSEC - 20.49).abs() < 0.01, "{}", shift / ARCSEC);
}

/// Astrometric direction against the 40-digit oracle. The direction of a 1e11-m vector formed
/// from f64 barycentric coordinates (3e-5 m granularity) is good to 3e-5 m / distance:
/// 2e-16 rad in deep space, 1e-13 at the Moon, 1.2e-12 at GNSS altitude.
#[test]
fn astrometric_direction_matches_mpmath() {
    let doc = fixture("nearfield.json");
    for case in doc["cases"].as_array().unwrap() {
        let name = case["name"].as_str().unwrap();
        let eph = fixture_system(&doc, case["system"].as_str().unwrap());
        let opts = options(&eph);
        let s1 = fixture_site(&doc, &case["sta1"]);
        let sta = Terrestrial::new(s1.as_ref(), &eph, &opts);
        let tgt: Box<dyn Worldline> = match case["target"].get("fixed") {
            Some(p) => Box::new(MockFixed(vec3(p))),
            None => Box::new(EphemerisBody { eph: &eph, body: Body(case["target"]["body"].as_i64().unwrap() as i32) }),
        };
        let p = point_at(tgt.as_ref(), &sta, Epoch::<Tt>::new(56655, f(&case["tt1"]))).unwrap();
        let err = (p.astrometric - vec3(&case["expect"]["astrometric"])).norm();
        let tol = if name.starts_with("gnss") {
            3e-12
        } else if name.starts_with("lunar") {
            3e-13
        } else {
            6e-16
        };
        assert!(err < tol, "{name}: {err:e} rad");
        // apparent = astrometric aberrated by the station's barycentric velocity (~1e-4 rad)
        let v = sta.at_tt(Epoch::<Tt>::new(56655, f(&case["tt1"]))).unwrap().state().vel;
        let first_order = (v - p.astrometric * v.dot(p.astrometric)) / C;
        assert!((p.apparent - p.astrometric - first_order).norm() < 2e-8, "{name}");
        let (ra, dec) = p.astrometric_radec();
        assert!((Vec3::from_lon_lat(ra, dec) - p.astrometric).norm() < 1e-15);
    }
    // a far-field source: astrometric = catalog direction, apparent within 21" of it
    let eph = mex_system();
    let opts = options(&eph);
    let st = site(40.0, 100.0);
    let k = Vec3::from_lon_lat(1.0, 0.3);
    let p = point_at_source(k, &Terrestrial::new(&st, &eph, &opts), epoch_tt() + 100.0).unwrap();
    assert!(p.astrometric == k && p.leg.is_none());
    let shift = p.apparent.cross(k).norm() / ARCSEC;
    assert!(shift > 5.0 && shift < 21.0, "{shift}");
}

/// A target displaced by a constant BCRS vector.
struct Shifted<'a>(&'a dyn Worldline, Vec3);
impl Worldline for Shifted<'_> {
    fn state(&self, tdb: Epoch<Tdb>) -> Result<State> {
        let s = self.0.state(tdb)?;
        Ok(State { pos: s.pos + self.1, vel: s.vel })
    }
}

/// Near-field Jacobian against central finite differences of the primary delay (target displaced
/// by +-100 km: c*tau changes by meters, resolved to 1e-9 m; odd-order truncation ~1e-7 relative).
/// Tolerance 2e-6 relative to the largest partial: it covers the neglected dependence of the
/// gravitational terms on the target position (1e-8) and the truncation.
#[test]
fn near_field_jacobian() {
    for (eph, sc) in [(with_earth_orbiters(mex_system()), Body::MEX), (with_earth_orbiters(vex_system()), Body(-901))] {
        let opts = options(&eph);
        let (sa, sb) = (site(57.0, 20.0), site(-31.0, 116.0));
        let (ta, tb) = (Terrestrial::new(&sa, &eph, &opts), Terrestrial::new(&sb, &eph, &opts));
        let gc = Terrestrial::new(&GeocenterSite, &eph, &opts);
        let tgt = EphemerisBody { eph: &eph, body: sc };
        for hour in [2.0, 11.0] {
            let tt = epoch_tt() + hour * 3600.0;
            for (a, b) in [(&gc, &tb), (&ta, &tb)] {
                let nf = near_field_delay(&tgt, a, b, tt).unwrap();
                let geocenter = a.at_tt(tt).unwrap().earth.pos;
                let part = delay_partials(&nf, geocenter);
                let rho = (nf.leg1.emitter.pos - geocenter).norm();
                let (east, north, radial) = sky_basis(nf.leg1.emitter.pos - geocenter);
                let step = if sc == Body::MEX { 1.0e5 } else { 1.0e3 };
                let fd = |dir: Vec3| {
                    let d = |s: f64| near_field_delay(&Shifted(&tgt, dir * s), a, b, tt).unwrap().total;
                    C * (d(step) - d(-step)) / (2.0 * step)
                };
                let scale = part.gradient.norm();
                for (analytic, numeric, what) in [
                    (part.d_ra_cosdec / rho, fd(east), "RA"),
                    (part.d_dec / rho, fd(north), "Dec"),
                    (part.d_range, fd(radial), "range"),
                ] {
                    assert!((analytic - numeric).abs() < 2e-6 * scale, "{sc} {what}: {analytic:e} vs {numeric:e}");
                }
            }
        }
    }
}

/// Far-field (u, v, w) and the far-field limit of the near-field Jacobian:
/// d(c tau)/d(RA cos Dec) -> -u, d(c tau)/d(Dec) -> -v, up to the 1e-4 of aberration and Earth
/// rotation during the delay.
#[test]
fn uvw_and_far_field_limit() {
    let k = Vec3::from_lon_lat(0.3, 0.5);
    let (east, north, radial) = sky_basis(k);
    assert!(east.cross(north).dot(radial) > 1.0 - 1e-15 && east.dot(north).abs() < 1e-16 && radial == k.unit());
    assert!((uvw(east * 3.0 + north * -2.0 + radial * 7.0, k) - Vec3::new(3.0, -2.0, 7.0)).norm() < 1e-14);
    assert!((uvw(Vec3::new(0.0, 0.0, 1.0), k).y - 0.5f64.cos()).abs() < 1e-15); // north pole: v = cos(dec)

    let eph = mex_system();
    let opts = options(&eph);
    let (sa, sb) = (site(57.0, 20.0), site(-31.0, 116.0));
    let (ta, tb) = (Terrestrial::new(&sa, &eph, &opts), Terrestrial::new(&sb, &eph, &opts));
    let tt = epoch_tt() + 3.3 * 3600.0;
    let ev = ta.at_tt(tt).unwrap();
    let nf = near_field_delay(&MockFixed(ev.earth.pos + k * (1e9 * AU)), &ta, &tb, tt).unwrap();
    let part = delay_partials(&nf, ev.earth.pos);
    let b = sb_pos(&sb, tt) - ev.gcrs.pos;
    let proj = uvw(b, k);
    assert!((part.d_ra_cosdec + proj.x).abs() < 5e-4 * b.norm(), "{} {}", part.d_ra_cosdec, proj.x);
    assert!((part.d_dec + proj.y).abs() < 5e-4 * b.norm(), "{} {}", part.d_dec, proj.y);
    // the geometric delay is -w/c to 1e-4
    assert!((nf.total * C + proj.z).abs() < 3e-4 * b.norm());
    // and the far-field delay changes by -u per unit of RA cos(Dec)
    let eps = 1e-6;
    let d = |k: Vec3| far_field_delay(k, &ta, &tb, tt).unwrap().total * C;
    let du = (d((k + east * eps).unit()) - d((k - east * eps).unit())) / (2.0 * eps);
    assert!((du + proj.x).abs() < 5e-4 * b.norm());
}

fn sb_pos(s: &doppio_model::mock::MockSite, tt: Epoch<Tt>) -> Vec3 {
    doppio_core::GroundSite::gcrs_state(s, tt).unwrap().pos
}
