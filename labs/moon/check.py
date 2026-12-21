"""Independent check of the design study (second pair of eyes). Plain functions, one file.

  python -I check.py geometry   projected baselines, polar visibility, LOVEX epochs: astropy + jplephem (DE440s) and the
                                IAU analytic lunar rotation, no SPICE and no line of geom.py; then compared with geom.py
  python -I check.py sens       baseline sensitivity and minimum brightness temperature, by hand
  python -I check.py imaging    with / without the Moon for new noise seeds and a different truth; fairness of the
                                Earth-only run; a source whose core flux changes during the month
  python -I check.py campaign   how many days, and which days, an image of a near-plane source needs
  python -I check.py double     double against single: converged float64 fit, noise realizations, a free lunar gain

Results go to out/check_*.json. Nothing here is used by run.py.
"""
import json, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
D = 12742.0                                    # km, the unit of the LOVEX paper
R_MOON = 1737.4                                # km (pck00011.tpc BODY301_RADII)
DE440S = os.path.join(os.path.dirname(os.path.dirname(HERE)), "data", "kernels", "de440s.bsp")
# ICRF3 S/X (Charlot et al. 2020), typed from the table: hours, minutes, seconds, degrees, arcmin, arcsec
SRC = {"3C 279": (12, 56, 11.1666, -5, 47, 21.525), "BL Lac": (22, 2, 43.2914, 42, 16, 39.980),
       "0454-234": (4, 57, 3.1792, -23, 24, 52.020), "AO 0235+164": (2, 38, 38.9301, 16, 36, 59.275),
       "3C 273": (12, 29, 6.6997, 2, 3, 8.598), "1334-127": (13, 37, 39.7828, -12, 57, 24.693),
       "OJ 287": (8, 54, 48.8749, 20, 6, 30.641), "0637-752": (6, 35, 46.5079, -75, 16, 16.816)}
# ITRF2020-u2024, meters (rounded to 1 m)
STA = {"MK": (-5464075, -2495248, 2148298), "Tianma": (-2826709, 4679237, 3274667), "Kunming": (-1281153, 5640864, 2682653),
       "Nanshan": (228310, 4631923, 4367064)}
# IAU WGCCRE lunar rotation, as printed in NAIF pck00011.tpc (BODY301_*, BODY3_NUT_PREC_ANGLES): degrees, degrees per century
E0 = np.array([125.045, 250.089, 260.008, 176.625, 357.529, 311.589, 134.963, 276.617, 34.226, 15.134, 119.743, 239.961, 25.053])
E1 = np.array([-1935.5364525, -3871.072905, 475263.3328725, 487269.629985, 35999.0509575, 964468.49931, 477198.869325,
               12006.300765, 63863.5132425, -5806.6093575, 131.84064, 6003.1503825, 473327.79642])
NRA = np.array([-3.8787, -0.1204, 0.0700, -0.0172, 0, 0.0072, 0, 0, 0, -0.0052, 0, 0, 0.0043])
NDEC = np.array([1.5419, 0.0239, -0.0278, 0.0068, 0, -0.0029, 0.0009, 0, 0, 0.0008, 0, 0, -0.0009])
NPM = np.array([3.5610, 0.1208, -0.0642, 0.0158, 0.0252, -0.0066, -0.0047, -0.0046, 0.0028, 0.0052, 0.0040, 0.0019, -0.0044])


def dump(name, obj):
    json.dump(obj, open(os.path.join(OUT, name), "w"), indent=1, default=float)


# ---------------------------------------------------------------- 1. geometry, sharing no code with geom.py

def srcvec(name):
    h, m, s, d, am, asec = SRC[name]
    ra = np.deg2rad(15 * (h + m / 60 + s / 3600))
    dec = np.deg2rad((abs(d) + am / 60 + asec / 3600) * (-1 if d < 0 else 1))
    return np.array([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])


def moon_geo(t, eph):
    """Geometric geocentric Moon (T, 3) km, ICRS axes: difference of barycentric positions (no light time, no aberration)."""
    from astropy.coordinates import get_body_barycentric, solar_system_ephemeris
    with solar_system_ephemeris.set(eph):
        return (get_body_barycentric("moon", t) - get_body_barycentric("earth", t)).xyz.to_value("km").T


def station_gcrs(xyz_m, t):
    from astropy import units as u
    from astropy.coordinates import GCRS, ITRS, CartesianRepresentation
    p = ITRS(CartesianRepresentation(*(np.array(xyz_m)[:, None] * np.ones(len(t))) * u.m), obstime=t).transform_to(GCRS(obstime=t))
    return p.cartesian.xyz.to_value("km").T


def moon_axes(t):
    """IAU analytic orientation of the Moon: unit vectors of the pole, prime meridian (x) and y, each (T, 3), ICRF."""
    d = t.tdb.jd - 2451545.0
    E = np.deg2rad(E0[None] + E1[None] * d[:, None] / 36525)
    a0 = np.deg2rad(269.9949 + 0.0031 * d / 36525 + np.sin(E) @ NRA)
    d0 = np.deg2rad(66.5392 + 0.0130 * d / 36525 + np.cos(E) @ NDEC)
    w = np.deg2rad(38.3213 + 13.17635815 * d - 1.4e-12 * d * d + np.sin(E) @ NPM)
    pole = np.stack([np.cos(d0) * np.cos(a0), np.cos(d0) * np.sin(a0), np.sin(d0)], 1)
    node = np.stack([-np.sin(a0), np.cos(a0), 0 * a0], 1)                 # ascending node of the lunar equator on the ICRF equator
    x = node * np.cos(w)[:, None] + np.cross(pole, node) * np.sin(w)[:, None]
    return pole, x, np.cross(pole, x)


def site(lat, lon, t):
    pole, x, y = moon_axes(t)
    lat, lon = np.deg2rad(lat), np.deg2rad(lon)
    return np.cos(lat) * np.cos(lon) * x + np.cos(lat) * np.sin(lon) * y + np.sin(lat) * pole


def proj(b, s):
    return np.linalg.norm(b - (b @ s)[:, None] * s, axis=1)


def geometry():
    from astropy import units as u
    from astropy.time import Time
    from astropy.utils import iers
    iers.conf.auto_download = False
    iers.conf.iers_degraded_accuracy = "ignore"
    sys.path.insert(0, HERE)
    import geom                                    # the builder's code: only for the comparison columns
    geom.load_kernels()
    out = {}
    # (a) projected baselines, three sources at three dates
    dates = ["2028-03-01T00:00:00", "2028-03-10T12:00:00", "2028-03-20T06:00:00"]
    t = Time(dates, scale="utc")
    mj, mb = moon_geo(t, DE440S), moon_geo(t, "builtin")
    z = site(-89.5, 0.0, t)
    mk = station_gcrs(STA["MK"], t)
    et = np.array([geom.times(d, [0.0])[0][0] for d in dates])
    r_b, rot_b = geom.moon(et)
    p_b = geom.surface_site(-89.5, 0.0, r_b, rot_b)[0]
    mk_b = np.array([geom.earth_station(geom.station_xyz(7617), geom.times(d, [0.0])[1])[0] for d in dates])
    print(f"Moon center, mine (astropy + jplephem, DE440s) minus geom.py (SPICE): {np.linalg.norm(mj - r_b, axis=1).max() * 1e3:.1f} m; "
          f"astropy built-in theory minus DE440s: {np.linalg.norm(mb - mj, axis=1).max():.0f} km")
    print("projected baseline in Earth diameters: geocenter - Moon center | Mauna Kea - site at 89.5 S, 0 E   (mine / geom.py)")
    rows = []
    for name in ("3C 279", "BL Lac", "0454-234"):
        s = srcvec(name)
        ra, dec = geom.source_radec(geom.SOURCES[name])
        for i, d in enumerate(dates):
            mine = (proj(mj[i:i + 1], s)[0] / D, proj((mj + R_MOON * z - mk)[i:i + 1], s)[0] / D)
            theirs = (np.hypot(*geom.uv(r_b[i:i + 1], ra, dec))[0] / D, np.hypot(*geom.uv((p_b - mk_b)[i:i + 1], ra, dec))[0] / D)
            rows.append(dict(source=name, utc=d, center_mine=mine[0], center_geom=theirs[0], mk_pole_mine=mine[1], mk_pole_geom=theirs[1],
                             builtin_minus_de440_D=proj(mb[i:i + 1], s)[0] / D - mine[0]))
            print(f"  {name:9s} {d}  {mine[0]:7.3f} / {theirs[0]:7.3f} | {mine[1]:7.3f} / {theirs[1]:7.3f}")
    out["projected"] = rows
    worst = max(max(abs(r["center_mine"] - r["center_geom"]), abs(r["mk_pole_mine"] - r["mk_pole_geom"])) for r in rows)
    print(f"  largest difference {worst * D:.1f} km ({worst:.4f} D)")
    out["projected_max_diff_km"] = worst * D
    assert worst * D < 5
    # (b) hours a south-pole site sees a source in the sidereal month from 2028-03-01, 15 min steps
    t = Time("2028-03-01T00:00:00", scale="utc") + np.arange(0, 27.32 * 86400, 900.0) * u.s
    pole = moon_axes(t)[0]
    z = site(-89.5, 0.0, t)
    _, rot_b = geom.moon(geom.times("2028-03-01T00:00:00", np.arange(0, 27.32 * 86400, 900.0))[0])
    z_b = np.einsum("tij,j->ti", rot_b, geom.unit(0.0, -89.5))
    print(f"zenith of the 89.5 S site, IAU analytic against geom.py (DE440 MOON_ME): largest angle {np.rad2deg(np.arccos(np.clip((z * z_b).sum(1), -1, 1))).max():.3f} deg")
    print("hours above the horizon in 655.7 h (site at 89.5 S, 0 E; in parentheses a site exactly at the pole), smooth sphere:")
    out["pole_hours"] = {}
    for name in ("0454-234", "0637-752", "1334-127", "3C 279", "AO 0235+164", "OJ 287", "3C 273", "BL Lac"):
        s = srcvec(name)
        el, el90, el_b = (np.rad2deg(np.arcsin(v @ s)) for v in (z, -pole, z_b))
        from astropy.coordinates import SkyCoord
        beta = SkyCoord(*(u.Quantity(np.rad2deg([np.arctan2(s[1], s[0]) % (2 * np.pi), np.arcsin(s[2])]), u.deg))).barycentricmeanecliptic.lat.deg
        r = dict(ecl_lat=float(beta), hours_0deg=float((el > 0).sum() / 4), hours_5deg=float((el > 5).sum() / 4), hours_0deg_exact_pole=float((el90 > 0).sum() / 4),
                 elev_min=float(el.min()), elev_max=float(el.max()), hours_0deg_geom=float((el_b > 0).sum() / 4), elev_max_geom=float(el_b.max()))
        out["pole_hours"][name] = r
        print(f"  {name:12s} ecl. lat. {beta:+6.1f}: {r['hours_0deg']:6.1f} h above 0 deg ({r['hours_0deg_exact_pole']:6.1f}), {r['hours_5deg']:6.1f} h above 5 deg, "
              f"elevation {r['elev_min']:+5.1f} to {r['elev_max']:+5.1f} deg;  geom.py: {r['hours_0deg_geom']:6.1f} h, max {r['elev_max_geom']:+5.1f}")
    # (c) the lunar equator precesses with the node (18.6 yr): elevation of near-ecliptic sources at the exact pole, by year
    yrs = np.arange(2028, 2047)
    tt = Time([f"{y}-03-01T00:00:00" for y in yrs], scale="utc")
    pl = moon_axes(tt)[0]
    out["pole_elev_by_year"] = {"year": yrs.tolist()}
    print("elevation at the exact south pole (smooth sphere) on 1 March of each year, deg:")
    for name in ("3C 279", "1334-127", "AO 0235+164", "OJ 287", "3C 273"):
        e = np.rad2deg(np.arcsin(-pl @ srcvec(name)))
        out["pole_elev_by_year"][name] = e.tolist()
        print(f"  {name:12s} " + " ".join(f"{x:+5.1f}" for x in e) + f"   (years {yrs[0]}-{yrs[-1]}; above the horizon in {int((e > 0).sum())} of {len(yrs)})")
    out["horizon_dip_deg"] = {f"{h} km": float(np.rad2deg(np.arccos(R_MOON / (R_MOON + h)))) for h in (0.5, 1, 2, 5)}
    print("dip of the horizon for a dish standing h above a smooth sphere:", {k: round(v, 2) for k, v in out["horizon_dip_deg"].items()}, "deg")
    # (d) the two LOVEX epochs (Hong et al., arXiv:2507.16317, sec. 6): middle of each 20 min session
    s = srcvec("AO 0235+164")
    out["lovex"] = []
    for utc, quoted in (("2024-10-18T13:40:00", 0.37), ("2025-01-23T10:30:00", 5.5)):
        t1 = Time([utc], scale="utc")
        m = moon_geo(t1, DE440S)
        ang = np.rad2deg(np.arccos(m[0] @ s / np.linalg.norm(m[0])))
        row = dict(utc=utc, quoted_D=quoted, moon_source_deg=float(ang), dist_km=float(np.linalg.norm(m[0])), center_D=float(proj(m, s)[0] / D), stations={})
        for k in ("Tianma", "Kunming", "Nanshan"):
            p = station_gcrs(STA[k], t1)
            el = np.rad2deg(np.arcsin(p[0] @ s / np.linalg.norm(p[0])))
            row["stations"][k] = dict(elev_geocentric=float(el), to_moon_center_D=float(proj(m - p, s)[0] / D))
        out["lovex"].append(row)
        print(f"LOVEX {utc}: Moon-source angle {ang:.2f} deg, distance {row['dist_km']:.0f} km, geocenter - Moon center {row['center_D']:.2f} D; "
              + "; ".join(f"{k} el {v['elev_geocentric']:.1f} deg, to Moon center {v['to_moon_center_D']:.2f} D" for k, v in row["stations"].items())
              + f"; paper: ~{quoted} D to QueQiao-2")
    mu = 4902.800                                   # km^3/s^2 (gm_de440.tpc BODY301_GM, rounded)
    a = (mu * (86400 / (2 * np.pi)) ** 2) ** (1 / 3)
    out["qq2"] = dict(a_km=a, apolune_radius_km=2 * a - (R_MOON + 300), apolune_altitude_km=2 * a - (R_MOON + 300) - R_MOON)
    print(f"QueQiao-2: a 24 h orbit has a = {a:.0f} km; with a 300 km perilune the apolune is {out['qq2']['apolune_altitude_km']:.0f} km above the surface, "
          f"{out['qq2']['apolune_radius_km']:.0f} km = {out['qq2']['apolune_radius_km'] / D:.2f} D from the center")
    dump("check_geometry.json", out)


# ---------------------------------------------------------------- 2. sensitivity by hand

def sens():
    k = 1.380649e-23
    area = 0.6 * np.pi * 12.0 ** 2 / 4                       # m^2, 12 m dish at 60 %
    sefd = 2 * k * 40.0 / area * 1e26                        # Jy
    sig = np.sqrt(327.0 * sefd / (2 * 2 * 512e6 * 300.0)) / 0.7   # Jy: two polarizations, 2 x bandwidth x time samples, efficiency 0.7
    b = 384400e3
    tb = np.pi * np.e / (2 * k) * b ** 2 * 7 * sig * 1e-26   # K, least T_b of a Gaussian giving 7 sigma on b (size at exp(-1) visibility)
    lov = 1.7566 * np.sqrt(50000.0 * 50.0 / (2 * 512e6 * 300.0))  # LOVEX table 3 convention: one polarization, 1/eta = 1.7566
    out = dict(area_m2=area, sefd_jy=sefd, sigma_mjy=sig * 1e3, det7_mjy=7e3 * sig, tb_min_K=tb, mjy_per_1e12K=1e12 / (np.pi * np.e / (2 * k) * b ** 2 * 1e-29),
               lovex_table3_512_mjy=lov * 1e3, study_over_lovex_convention=1.7566 * 0.7 * np.sqrt(2),
               lovex_rate_gbps=dict(one_pol_2bit_512MHz=2 * 512e6 * 2 / 1e9, two_pol_2bit_512MHz=2 * 512e6 * 2 * 2 / 1e9))
    print(f"12 m, 40 K, 60 %: effective area {area:.2f} m^2, SEFD {sefd:.0f} Jy")
    print(f"with one VLBA dish (327 Jy), 512 MHz, 300 s, two polarizations, eta 0.7: sigma {sig * 1e3:.3f} mJy, 7 sigma {7e3 * sig:.2f} mJy")
    print(f"least brightness temperature at 384 400 km: {tb:.3e} K; 1e12 K gives at most {out['mjy_per_1e12K']:.3f} mJy")
    print(f"LOVEX table 3, 512 MHz: {lov * 1e3:.2f} mJy (paper 5.0). The study's convention gives a noise {out['study_over_lovex_convention']:.2f} times lower "
          f"than LOVEX's for the same SEFDs, bandwidth and time")
    print(f"512 MHz at 2 bit: {out['lovex_rate_gbps']['one_pol_2bit_512MHz']:.3f} Gbit/s for one polarization, {out['lovex_rate_gbps']['two_pol_2bit_512MHz']:.3f} for two "
          "(LOVEX table 2: sampling 2048 Msps, storage read-in 2048 Mbps)")
    # Interstellar scattering at the study's frequencies on a line of sight away from the Galactic plane. Johnson et al.
    # 2016 (arXiv:1601.05810, sec. 4): NE2001 predicts 0.75 mas at 1 GHz for 3C 273 (b = +64 deg, "typical of extragalactic
    # sources well away from the Galactic plane"), scaled as lambda^2 (or lambda^(11/5)); their sec. 2.2: the scattered size
    # (FWHM) is sqrt(2 ln 2)/pi * lambda / r0 for a distant source, r0 = phase coherence length. The ensemble-average
    # visibility of a point source on a baseline b is then exp(-(b/r0)^a / 2), a = 2 or 5/3.
    uas = np.pi / 180 / 3600e6
    out["scattering"] = {}
    for f in (8.419, 15.363, 22.236, 43.124):
        lam = 299792458.0 / (f * 1e9)
        row = {}
        for tag, expo, a in (("lambda^2", 2.0, 2.0), ("lambda^2.2", 2.2, 5 / 3)):
            th = 750.0 * f ** -expo                                   # uas
            r0 = np.sqrt(2 * np.log(2)) / np.pi * lam / (th * uas) / 1e3   # km
            row[tag] = dict(theta_scatt_uas=th, r0_km=r0, vis_factor_at_384400km=float(np.exp(-0.5 * (384400.0 / r0) ** a)),
                            core_fwhm_uas_this_study=15.0 * 8.419 / f)
        out["scattering"][f"{f} GHz"] = row
        print(f"scattering at {f:6.3f} GHz: size {row['lambda^2.2']['theta_scatt_uas']:.2f}-{row['lambda^2']['theta_scatt_uas']:.2f} uas, "
              f"coherence length {row['lambda^2']['r0_km']:.3g}-{row['lambda^2.2']['r0_km']:.3g} km, visibility of a point at 384 400 km "
              f"x{row['lambda^2']['vis_factor_at_384400km']:.2f}-{row['lambda^2.2']['vis_factor_at_384400km']:.2f}")
    # How fast may the core change? T_obs = T_int * delta / (1 + z); a region of angular size theta can vary in
    # (1 + z) / delta times its light-crossing time. Example redshift 0.5 (not a measured value of any source here).
    from astropy.cosmology import Planck18             # parameters only (its integrals need scipy): flat, matter + Lambda
    zz = np.linspace(0, 0.5, 2001)
    inv_e = 1 / np.sqrt(Planck18.Om0 * (1 + zz) ** 3 + 1 - Planck18.Om0)
    pc_per_uas = 299792.458 / Planck18.H0.value * float(((inv_e[1:] + inv_e[:-1]) / 2 * np.diff(zz)).sum()) / 1.5 * 1e6 * uas
    cross_days = 15.0 * pc_per_uas * 3.2616 * 365.25                      # light days across 15 uas
    out["variability"] = dict(z=0.5, pc_per_uas=pc_per_uas, light_days_across_15uas=cross_days,
                              boost_needed={f"{tint:.2e} K": dict(delta_over_1pz=2e13 / tint, min_days_for_2e13K=cross_days / (2e13 / tint),
                                                                 min_days_for_2e12K=cross_days * (47.4 / 15) / max(2e12 / tint, 1))
                                            for tint in (10 ** 11.5, 1e12)})
    for tint, v in out["variability"]["boost_needed"].items():
        print(f"intrinsic limit {tint}: 2e13 K observed needs delta/(1+z) = {v['delta_over_1pz']:.0f}; a 15 uas core at z = 0.5 "
              f"({15 * pc_per_uas:.3f} pc, {cross_days:.0f} light days) may then vary in {v['min_days_for_2e13K']:.1f} days; "
              f"the 47 uas core of the 2e12 K model in {v['min_days_for_2e12K']:.0f} days")
    out["band_smearing"] = dict(frac_bw=512e6 / 8.419e9, fov_uas_at_fringe_18p2=18.2 / (512e6 / 8.419e9))
    print(f"512 MHz is {out['band_smearing']['frac_bw']:.3f} of 8.419 GHz: a band-averaged visibility at 18.2 uas fringe spacing is washed out "
          f"beyond about {out['band_smearing']['fov_uas_at_fringe_18p2']:.0f} uas from the phase center")
    dump("check_sens.json", out)


# ---------------------------------------------------------------- 3. what the Moon adds: seeds, another truth, fairness

# A different truth: an unequal double, 0.5 Jy at 1e13 K and 0.25 Jy at 5e12 K (both 29 uas across), 80 uas apart at
# position angle 110 deg (the study's jet runs at -120 deg), nothing extended. (flux Jy, east uas, north uas, FWHM uas)
DOUBLE = np.array([[0.50, -112.0, -74.0, 29.4], [0.25, -187.0, -46.6, 29.4]])


def imaging():
    sys.path.insert(0, HERE)
    import sim, jets
    dev = jets.device()
    m12 = sim.lunar_sefd(12, 40, 0.6)
    rows = []

    def run(label, source, site, comps, seed, moon_sefd=m12, drift=0.0, scint=0.0, gain=1.0, lunar_sys=0.0, extra=False):
        g = sim.month_geometry(source, site, "VLBA", 8.4)
        d = sim.simulate(g, 8.4, sim.SEFD, moon_sefd, 512e6, comps, seed=seed)
        if drift or scint:
            # drift: flux of component 0 changes linearly by `drift` over the month. scint: the two compact components
            # (0 and 1) are multiplied by 1 + scint * N(0, 1), a new value every two days. Same noise as the static case.
            fac = 1 + scint * np.random.default_rng(1000 + seed).standard_normal(int(g["days"] // 2) + 1)
            for part in "EM":
                p = d[part]
                tt = g["t"][p["slot"]]
                c = np.repeat(comps[None], len(p["u"]), 0)
                c[:, 0, 0] *= 1 + drift * (tt / g["t"][-1] - 0.5)
                c[:, :2, 0] *= fac[(tt // 172800).astype(int)][:, None]
                true = sim.comp_vis(p["u"], p["v"], c)
                p["vis"], p["true"] = p["vis"] - p["true"] + true, true
        d["M"]["vis"] = d["M"]["vis"] * gain        # amplitude scale of the lunar antenna wrong by a constant factor
        if lunar_sys:                               # the non-closing error the Earth baselines carry, on the lunar ones too
            err = lunar_sys * np.abs(d["M"]["true"])
            rs = np.random.default_rng(2000 + seed)
            d["M"]["vis"] = d["M"]["vis"] + err * (rs.standard_normal(len(err)) + 1j * rs.standard_normal(len(err)))
            d["M"]["sig"] = np.hypot(d["M"]["sig"], err)
        sel = (0, d["nslot"])
        fid = lambda im: sim.fidelity(im, comps, 8.4, 20.0)
        imE, cE, _, _, _ = sim.image(d, sel, 8.4, dev, False)
        _, imM, chi, nM, _ = sim.image_pair(d, sel, 8.4, dev, (imE, cE))
        r = dict(label=label, source=source, site=site, seed=seed, n_moon_vis=nM, det_frac=float((d["slot_snr"][np.unique(d["M"]["slot"])] >= sim.SNR_DET).mean()),
                 ncc_E=fid(imE), ncc_EM=fid(imM), chi2_E=cE, chi2_M=chi[1])
        if extra:
            # the Earth-only run given exactly what the Earth + Moon run gets: two more rounds, the last from a blurred start
            im2 = sim.image(d, sel, 8.4, dev, False, img0=imE)[0]
            im3, c3 = sim.image(d, sel, 8.4, dev, False, img0=sim.blur(im2, 3.0))[:2]
            r.update(ncc_E_three_rounds=fid(im3), chi2_E_three_rounds=c3)
            for lam in ((1e-4, 0.03), (1e-3, 0.03), (1e-2, 3.0)):      # weaker and stronger regularization, Earth only
                im, c = sim.image(d, sel, 8.4, dev, False, lam=lam)[:2]
                r[f"ncc_E_lam_{lam[0]:g}_{lam[1]:g}"] = fid(im)
                r[f"chi2_E_lam_{lam[0]:g}_{lam[1]:g}"] = c
            # a scale for the metric: what the truth itself scores when smoothed to coarser resolutions
            for b in (850.0, 200.0, 150.0, 100.0, 60.0):
                r[f"ncc_truth_at_{b:.0f}uas"] = fid(sim.truth_image(comps, 8.4, b))
        rows.append(r)
        print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items()}, flush=True)

    t0 = time.perf_counter()
    study = sim.components(8.4, 2e13)
    for seed in (11, 12, 13, 14, 15, 16):
        run("study truth", "3C 279", "nearside", study, seed, extra=seed == 11)
    for seed in (21, 22, 23, 24):
        run("double truth", "3C 279", "nearside", DOUBLE, seed, extra=seed == 21)
    for seed in (21, 22):
        run("double truth", "0454-234", "pole", DOUBLE, seed)
    run("study truth", "0454-234", "pole", study, 11)
    run("study truth, core flux +-10 % over the month", "3C 279", "nearside", study, 11, drift=0.2)
    run("study truth, core flux +-25 % over the month", "3C 279", "nearside", study, 11, drift=0.5)
    run("study truth, compact components scintillating 5 % rms, new value every 2 days", "3C 279", "nearside", study, 11, scint=0.05)
    run("study truth, 1 % non-closing error on the lunar baselines too", "3C 279", "nearside", study, 11, lunar_sys=0.01)
    run("study truth, lunar amplitudes 10 % high", "3C 279", "nearside", study, 11, gain=1.1)
    run("study truth, lunar amplitudes 3 % high", "3C 279", "nearside", study, 11, gain=1.03)
    # LOVEX as built in a QueQiao-2-like orbit: lunar noise by LOVEX's own convention (table 3: one polarization,
    # 1/eta = 1.7566) is 1.74 times the study's, i.e. the lunar SEFD times 3.02
    lov = sim.lunar_sefd(4.2, 89.3, 0.35)
    for tb in (2e13, 2e12):
        for f in (1.0, (1.7566 * 0.7) ** 2 * 2):
            run(f"LOVEX dish in orbit, T_b {tb:.0e} K, lunar noise x{np.sqrt(f):.2f}", "3C 279", "orbiter", sim.components(8.4, tb), 11, moon_sefd=lov * f)
    out = dict(rows=rows, seconds=time.perf_counter() - t0, device=str(dev))
    for lab, site in (("study truth", "nearside"), ("double truth", "nearside"), ("double truth", "pole")):
        e = np.array([[r["ncc_E"], r["ncc_EM"]] for r in rows if r["label"] == lab and r["site"] == site])
        out[f"{lab} / {site}"] = dict(n=len(e), ncc_E_mean=e[:, 0].mean(), ncc_E_min=e[:, 0].min(), ncc_E_max=e[:, 0].max(),
                                      ncc_EM_mean=e[:, 1].mean(), ncc_EM_min=e[:, 1].min(), ncc_EM_max=e[:, 1].max())
        print(lab, site, {k: round(v, 3) for k, v in out[f"{lab} / {site}"].items()})
    dump("check_imaging.json", out)


def campaign():
    """How long, and when: campaigns of n days ending at the end of the month (the near side's passage for 3C 279 is at
    day 26.1) and one-day passes at different distances from the passage."""
    sys.path.insert(0, HERE)
    import sim, jets, geom
    dev = jets.device()
    comps = sim.components(8.4, 2e13)
    g = sim.month_geometry("3C 279", "nearside", "VLBA", 8.4)
    b_all = np.hypot(g["uM"], g["vM"]) / geom.D_EARTH
    rows = []
    for seed in (0, 11):
        d = sim.simulate(g, 8.4, sim.SEFD, sim.lunar_sefd(12, 40, 0.6), 512e6, comps, seed=seed)
        n = d["nslot"]
        c = d["M"]["slot"][np.argmin(b_all)]                       # slot of the shortest projection
        sels = [(f"last {k} days", (n - k * 96, n)) for k in (2, 3, 4, 5, 7, 10)]
        sels += [(f"one day centered {off:+.0f} d from the passage", (c + int(off * 96) - 48, c + int(off * 96) + 48)) for off in (0, -1, -2, -4)]
        for label, sel in sels:
            k = (d["M"]["slot"] >= sel[0]) & (d["M"]["slot"] < sel[1])
            pa = np.rad2deg(np.arctan2(g["uM"][k], g["vM"][k])) % 180
            imE, imM, chi, nM, _ = sim.image_pair(d, sel, 8.4, dev)
            rows.append(dict(seed=seed, campaign=label, days=[sel[0] / 96, sel[1] / 96], n_moon_vis=nM, b_min_D=float(b_all[k].min()), b_max_D=float(b_all[k].max()),
                             pa_range_deg=float(np.ptp(pa)), ncc_E=sim.fidelity(imE[0], comps, 8.4, 20.0), ncc_EM=sim.fidelity(imM, comps, 8.4, 20.0), chi2_M=chi[1]))
            r = rows[-1]
            print(f"seed {seed}: {label} (days {r['days'][0]:.1f}-{r['days'][1]:.1f}): {nM} lunar vis, |B| {r['b_min_D']:.1f}-{r['b_max_D']:.1f} D, position angles over "
                  f"{r['pa_range_deg']:.0f} deg, NCC {r['ncc_E']:.3f} -> {r['ncc_EM']:.3f}, lunar chi2 {r['chi2_M']:.2f}", flush=True)
    dump("check_campaign.json", dict(passage_day=float(g["slotM"][np.argmin(b_all)] / 96), rows=rows))


# ---------------------------------------------------------------- 4. double against single, fitted properly

def moments(comps):
    """Flux, centroid (uas) and FWHM major, minor (uas), position angle (rad, north through east) of the Gaussian
    with the same zeroth, first and second moments as the components (flux, east, north, FWHM)."""
    f, r, s2 = comps[:, 0], comps[:, 1:3], comps[:, 3] ** 2 / (8 * np.log(2))
    c = (f[:, None] * r).sum(0) / f.sum()
    cov = sum(fi * (si * np.eye(2) + np.outer(ri - c, ri - c)) for fi, ri, si in zip(f, r, s2)) / f.sum()
    val, vec = np.linalg.eigh(cov)
    return f.sum(), c, np.sqrt(8 * np.log(2) * val[1]), np.sqrt(8 * np.log(2) * val[0]), np.arctan2(vec[0, 1], vec[1, 1])


def fit_single(d, comps, with_moon, noisy, free_gain=False):
    """Smallest chi-squared of ONE elliptical Gaussian (flux, center, major, minor, angle; optionally a constant
    amplitude factor of the lunar antenna) against the visibilities of `comps`, minus the chi-squared of the true
    model on the same data (0 without noise). float64, L-BFGS to convergence from three starts. The lunar phase is
    free in every scan, lunar scans count only if detected: the study's rules, in my own code."""
    import torch
    T = lambda a: torch.tensor(np.asarray(a))
    key = "vis" if noisy else "true"
    e, m = d["E"], d["M"]
    k = m["det"]
    uas = np.pi / 180 / 3600e6
    E = (T(e["u"] * uas), T(e["v"] * uas), T(e[key]), T(1 / e["sig"] ** 2))
    sl = np.unique(m["slot"][k], return_inverse=True)[1]
    M = (T(m["u"][k] * uas), T(m["v"][k] * uas), T(m[key][k]), T(1 / m["sig"][k] ** 2), T(sl), int(sl.max()) + 1 if len(sl) else 0) if with_moon and k.any() else None

    def lunar(v, mod, w, slot, ns):
        c = torch.zeros(ns, dtype=torch.complex128).index_add(0, slot, w * v * torch.conj(mod))
        return (w * (v.abs() ** 2 + mod.abs() ** 2)).sum() - 2 * c.abs().sum()

    def chi2(p):
        a, b, pa = torch.exp(p[3]), torch.exp(p[4]), p[5]
        tot = 0.0
        for part in (E, M):
            if part is None:
                continue
            u, v = part[0], part[1]
            up, vp = u * torch.sin(pa) + v * torch.cos(pa), u * torch.cos(pa) - v * torch.sin(pa)
            mod = p[0] * torch.exp(-(np.pi ** 2 / (4 * np.log(2))) * ((a * up) ** 2 + (b * vp) ** 2)) * torch.exp(2j * np.pi * (u * p[1] + v * p[2]))
            tot = tot + ((part[3] * (part[2] - mod).abs() ** 2).sum() if part is E else lunar(part[2], torch.exp(p[6]) * mod, *part[3:]))
        return tot

    ref = 0.0
    if noisy:
        ref = float((E[3] * (E[2] - T(e["true"])).abs() ** 2).sum())
        if M is not None:
            ref += float(lunar(M[2], T(m["true"][k]), *M[3:]))
    f, c, maj, mnr, pa = moments(comps)
    best = np.inf
    for s_maj, s_min in ((1.0, 1.0), (1.4, 0.7), (0.7, 1.0)):
        p = torch.tensor([f, c[0], c[1], np.log(maj * s_maj), np.log(mnr * s_min), pa, 0.0], requires_grad=True)
        opt = torch.optim.LBFGS([p], max_iter=400, history_size=30, tolerance_grad=1e-10, tolerance_change=1e-13, line_search_fn="strong_wolfe")

        def closure():
            opt.zero_grad()
            loss = chi2(p)
            loss.backward()
            if not free_gain:
                p.grad[6] = 0.0
            return loss

        opt.step(closure)
        best = min(best, float(chi2(p.detach())))
    return best - ref


def pair(sep, pa_deg, flux=(0.15, 0.15), tb=(2e13, 2e13), fwhm=None):
    """Two circular Gaussians `sep` uas apart at position angle pa_deg; sizes from the brightness temperatures, or both
    `fwhm` uas (then sep = 0 is exactly one Gaussian whatever the flux ratio)."""
    fw = [fwhm, fwhm] if fwhm else [1e3 * np.sqrt(1.2238e12 * f / (8.419 ** 2 * t)) for f, t in zip(flux, tb)]
    dx, dy = sep * np.sin(np.deg2rad(pa_deg)) / 2, sep * np.cos(np.deg2rad(pa_deg)) / 2
    return np.array([[flux[0], dx, dy, fw[0]], [flux[1], -dx, -dy, fw[1]]])


def double():
    sys.path.insert(0, HERE)
    import torch, sim
    torch.set_default_dtype(torch.float64)
    torch.set_num_threads(8)
    m12 = sim.lunar_sefd(12, 40, 0.6)
    grid = np.geomspace(1, 3000, 29)                 # the study's separations
    pas = np.arange(0, 180, 30.0)
    out = {}
    t0 = time.perf_counter()

    def table(label, source, site, seps, with_moon, free_gain=False, **kw):
        g = sim.month_geometry(source, site, "VLBA", 8.4)
        dchi = np.array([[fit_single(sim.simulate(g, 8.4, sim.SEFD, m12, 512e6, pair(s, pa, **kw)), pair(s, pa, **kw), with_moon, False, free_gain)
                          for pa in pas] for s in seps])
        dm = sim.dmin(dchi, seps)
        out[label] = dict(seps=list(seps), pas=list(pas), dchi2=dchi.tolist(), dmin_by_pa=dm.tolist(), dmin_median=float(np.median(dm)), dmin_worst=float(dm.max()))
        print(f"{label}: smallest separation with expected delta chi2 >= 25, by position angle {np.round(dm, 1)} uas; median {np.median(dm):.1f}, worst {dm.max():.1f}"
              f"   [{time.perf_counter() - t0:.0f} s]", flush=True)

    # (a) the study's own case and rule, converged in float64 (study: 4.9 median, 23-31 worst; Earth only 200; pole 4.2, 5.6 worst)
    table("3C 279 near side, month, Earth + Moon", "3C 279", "nearside", grid[4:15], True)
    table("3C 279, month, Earth only", "3C 279", "nearside", grid[14:22], False)
    table("0454-234 pole, month, Earth + Moon", "0454-234", "pole", grid[3:10], True)
    # (b) the lunar antenna's amplitude scale not known: one more free parameter
    table("3C 279 near side, month, Earth + Moon, lunar gain free", "3C 279", "nearside", grid[4:15], True, free_gain=True)
    table("0454-234 pole, month, Earth + Moon, lunar gain free", "0454-234", "pole", grid[3:12], True, free_gain=True)
    # (c) another truth: unequal double, 0.2 and 0.1 Jy, both 15 uas across (1.5e13 and 7.7e12 K)
    uneq = dict(flux=(0.2, 0.1), fwhm=15.0)
    table("3C 279 near side, month, Earth + Moon, unequal double", "3C 279", "nearside", grid[1:15], True, **uneq)
    table("3C 279, month, Earth only, unequal double", "3C 279", "nearside", grid[11:22], False, **uneq)
    # (d) noise realizations, position angle 40 deg (not on the study's grid): chi2(best single) - chi2(true double)
    g = sim.month_geometry("3C 279", "nearside", "VLBA", 8.4)
    out["noisy"] = []
    for label, kw in (("equal double, 2e13 K", {}), ("unequal double, 0.2 + 0.1 Jy, 15 uas", uneq)):
        for sep in (0.0, 3.0, 5.0, 8.0, 12.0):
            c = pair(sep, 40.0, **kw)
            exp = fit_single(sim.simulate(g, 8.4, sim.SEFD, m12, 512e6, c), c, True, False)
            got = [fit_single(sim.simulate(g, 8.4, sim.SEFD, m12, 512e6, c, seed=s), c, True, True) for s in (31, 32, 33, 34, 35)]
            out["noisy"].append(dict(truth=label, sep_uas=sep, expected=exp, realized=got))
            print(f"{label}, {sep:4.1f} uas at 40 deg, Earth + Moon: expected {exp:7.1f}; five noise seeds {np.round(got, 1)}   [{time.perf_counter() - t0:.0f} s]", flush=True)
    dump("check_double.json", out)


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    {"geometry": geometry, "sens": sens, "imaging": imaging, "campaign": campaign, "double": double}[sys.argv[1]]()
