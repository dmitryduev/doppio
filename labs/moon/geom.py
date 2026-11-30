"""Geometry of an Earth-Moon interferometer. Plain functions.

Moon: SPICE (DE440s ephemeris, DE440 lunar orientation, MOON_ME frame for selenographic coordinates).
Earth stations: ITRF2020 coordinates rotated to the celestial frame with astropy (IAU 2006/2000A).
All positions are geometric (no light-time correction: the Moon moves ~1.3 km in the 1.3 s light
time, 3e-6 of the baseline; it matters for the correlator model, not for (u, v) coverage).
Frames: SPICE "J2000" (= ICRF for DE440) and astropy GCRS axes are treated as identical (20 mas).
Units: km, seconds, degrees at the interfaces.

Self-check and LOVEX validation: python -I geom.py
"""
import os, sys
import numpy as np
import spiceypy as sp
from astropy import units as au
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time
from astropy.utils import iers

iers.conf.auto_download = False                  # nothing is fetched behind our back
iers.conf.iers_degraded_accuracy = "ignore"      # 2028: UT1-UTC and polar motion unknown, taken as 0 (< 0.5 km at the station)

HERE = os.path.dirname(os.path.abspath(__file__))
KERN = os.path.join(HERE, "data", "kernels")
DOPPIO = os.path.dirname(os.path.dirname(HERE))
SSC = os.path.join(DOPPIO, "crates", "doppio-station", "data", "itrf2020-u2024_vlbi.ssc")
ICRF3 = os.path.join(DOPPIO, "crates", "doppio-station", "data", "icrf3sx.txt")   # read-only; public ICRF3 S/X table
C_KM = 299792.458
D_EARTH = 12742.0  # km, mean Earth diameter (unit used by the LOVEX paper for projected baselines)

# name -> CDP number in the ITRF2020 file
VLBA = {"BR": 7614, "FD": 7613, "HN": 7618, "KP": 7610, "LA": 7611, "MK": 7617, "NL": 7612, "OV": 7616, "PT": 7234, "SC": 7615}
EVN = {"EF": 7203, "MC": 7230, "NT": 7547, "O6": 7213, "YS": 7386, "UR": 7330, "T6": 7379, "KM": 7367, "HH": 7232, "MH": 7385}
SOUTH = {"PA": 7202, "HO": 7242, "TI": 1543, "HH": 7232, "WW": 7377, "KE": 7375, "YG": 7376}   # Parkes, Hobart 26 m, Tidbinbilla 70 m, HartRAO, Warkworth, Katherine, Yarragadee
ARRAYS = {"VLBA": VLBA, "EVN": EVN, "EVN+VLBA": {**EVN, **VLBA}, "SOUTH": SOUTH}

# IERS names in ICRF3. The first seven are the required set; 0235+164 is the LOVEX target;
# the rest lie at southern ecliptic latitude (what a south-pole site can see).
SOURCES = {"BL Lac": "2200+420", "3C 273": "1226+023", "3C 279": "1253-055", "M87": "1228+126", "OJ 287": "0851+202",
           "3C 84": "0316+413", "3C 454.3": "2251+158", "AO 0235+164": "0235+164", "1334-127": "1334-127",
           "3C 120": "0430+052", "0454-234": "0454-234", "0537-441": "0537-441", "0637-752": "0637-752"}

# Lunar elements. Surface: selenographic (lat, lon) in degrees, MOON_ME frame, spherical Moon.
# "pole" stands for a base at the pole itself; "artemis84" is a site at the equatorward edge of the Artemis
# landing zone (NASA: candidate regions lie within 6 deg of latitude of the pole), on the near-side meridian.
SITES = {"pole": (-89.5, 0.0), "artemis84": (-84.0, 0.0), "nearside": (0.0, 0.0), "farside": (0.0, 180.0)}
# Queqiao-2 as published in Hong et al. (arXiv:2507.16317, sec. 2.2): period ~24 h, periselene ~300 km,
# inclination ~118.2 deg (retrograde). The paper prints "aposelene about 160,000 km"; a 24 h period with a
# 300 km periselene gives 15,727 km (Kepler's third law, below), so that is a misprint for ~16,000 km.
QQ2 = dict(period_h=24.0, peri_alt=300.0, inc=118.2, argp=90.0, node=0.0, m0=0.0)   # argp, node, m0: NOT published


def load_kernels():
    if sp.ktotal("ALL"):
        return
    for f in ("naif0012.tls", "de440s.bsp"):
        sp.furnsh(os.path.join(DOPPIO, "data", "kernels", f))
    for f in ("pck00011.tpc", "gm_de440.tpc", "moon_pa_de440_200625.bpc", "moon_de440_250416.tf"):
        sp.furnsh(os.path.join(KERN, f))


def station_xyz(cdp):
    """ITRF2020 position (km) of a station by CDP number: last solution in the file, reference epoch
    (velocities ignored: centimetres per year)."""
    xyz = None
    for line in open(SSC):
        if line[32:36] == f"{cdp:4d}" and line[26:30] == "VLBI":
            xyz = [float(x) / 1e3 for x in line[36:76].split()]
    if xyz is None:
        raise KeyError(cdp)
    return np.array(xyz)


def source_radec(iers_name):
    """ICRF3 S/X position in degrees."""
    for line in open(ICRF3):
        if line.startswith(iers_name + " "):
            f = line.split()
            ra = 15 * (float(f[2]) + float(f[3]) / 60 + float(f[4]) / 3600)
            sgn = -1 if f[5].startswith("-") else 1
            dec = sgn * (abs(float(f[5])) + float(f[6]) / 60 + float(f[7]) / 3600)
            return ra, dec
    raise KeyError(iers_name)


def unit(ra, dec):
    ra, dec = np.deg2rad(ra), np.deg2rad(dec)
    return np.array([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])


def ecl_lat(ra, dec):
    return SkyCoord(ra * au.deg, dec * au.deg).barycentricmeanecliptic.lat.deg


def times(utc0, dt):
    """UTC start (ISO string) and offsets dt (s) -> SPICE ET array, astropy Time array."""
    load_kernels()
    return sp.str2et(utc0) + np.asarray(dt, float), Time(utc0, scale="utc") + np.asarray(dt, float) * au.s


def earth_station(xyz_km, t):
    """Geocentric celestial position (T, 3) km of an ITRF point at astropy times t."""
    loc = EarthLocation.from_geocentric(*(xyz_km * au.km))
    return loc.get_gcrs_posvel(t)[0].xyz.to_value(au.km).T


def moon(et):
    """Geocentric position of the Moon's centre (T, 3) km and rotation MOON_ME -> J2000 (T, 3, 3)."""
    r = np.array(sp.spkpos("MOON", et, "J2000", "NONE", "EARTH")[0])
    rot = np.array([sp.pxform("MOON_ME", "J2000", e) for e in et])
    return r, rot


def moon_radius():
    load_kernels()
    return float(sp.bodvrd("MOON", "RADII", 3)[1][0])


def surface_site(lat, lon, r_moon, rot):
    """Geocentric position (T, 3) km and local zenith (T, 3) of a selenographic site on a sphere."""
    z = np.einsum("tij,j->ti", rot, unit(lon, lat))
    return r_moon + moon_radius() * z, z


def orbiter(el, et, r_moon):
    """Two-body Keplerian orbit about the Moon. Elements (dict as QQ2) refer to the Moon's equator and
    prime meridian (MOON_ME) frozen at et[0], epoch of m0 = et[0]. No perturbations (the real orbit's node
    and perilune drift). Returns geocentric position (T, 3) km and the Moon-centred vector."""
    mu = float(sp.bodvrd("MOON", "GM", 1)[1][0])
    a = (mu * (el["period_h"] * 3600 / (2 * np.pi)) ** 2) ** (1 / 3)
    rp = moon_radius() + el["peri_alt"]
    elts = [rp, 1 - rp / a, *np.deg2rad([el["inc"], el["node"], el["argp"], el["m0"]]), et[0], mu]
    rot0 = np.array(sp.pxform("MOON_ME", "J2000", et[0]))
    d = np.array([sp.conics(elts, e)[:3] for e in et]) @ rot0.T
    return r_moon + d, d


def uv(b, ra, dec):
    """Baseline vectors (T, 3) -> u (east), v (north) in the units of b."""
    ra, dec = np.deg2rad(ra), np.deg2rad(dec)
    e = np.array([-np.sin(ra), np.cos(ra), 0.0])
    n = np.array([-np.sin(dec) * np.cos(ra), -np.sin(dec) * np.sin(ra), np.cos(dec)])
    return b @ e, b @ n


def elevation(zenith, s):
    return np.rad2deg(np.arcsin(np.clip(zenith @ s, -1, 1)))


def blocked(pos, body_pos, body_radius, s):
    """True where the direction s, seen from pos, passes through a sphere at body_pos."""
    d = body_pos - pos
    dist = np.linalg.norm(d, axis=-1)
    return (d @ s) / dist > np.sqrt(np.clip(1 - (body_radius / dist) ** 2, 0, 1))


def lunar_element(name, et, r_moon, rot, s, horizon=0.0):
    """Position (T, 3) km of the lunar element and whether it can see direction s.
    Surface sites: source above `horizon` degrees (smooth sphere) and not behind the Earth.
    Orbiter: source not behind the Moon."""
    if name in SITES:
        p, z = surface_site(*SITES[name], r_moon, rot)
        return p, (elevation(z, s) > horizon) & ~blocked(p, np.zeros(3), 6378.14, s)
    p, d = orbiter(QQ2, et, r_moon)
    return p, ~blocked(p, r_moon, moon_radius(), s)


def earth_sees(p_sta, r_moon, s, min_el=10.0):
    """Station above min_el degrees (geocentric zenith: 0.2 deg off the geodetic one) and not looking through the Moon."""
    z = p_sta / np.linalg.norm(p_sta, axis=-1, keepdims=True)
    return (elevation(z, s) > min_el) & ~blocked(p_sta, r_moon, moon_radius(), s)


def orbit_normal(et):
    """Unit normal of the Moon's geocentric orbit, averaged over et."""
    st = np.array(sp.spkezr("MOON", et, "J2000", "NONE", "EARTH")[0])
    n = np.cross(st[:, :3], st[:, 3:]).mean(0)
    return n / np.linalg.norm(n)


# ---------------------------------------------------------------- validation against LOVEX

def lovex():
    """Projected baselines for the two fringe detections on AO 0235+164 reported by Hong et al.
    (arXiv:2507.16317, sec. 6 and Fig. 17): 2024-10-18 13:30-13:50 UTC, ~0.37 Earth diameters;
    2025-01-23 10:20-10:40 UTC, ~5.5 Earth diameters; stations Tianma, Kunming, Nanshan (Urumqi)."""
    ra, dec = source_radec("0235+164")
    s = unit(ra, dec)
    sta = {"Tianma": 7379, "Kunming": 7367, "Nanshan": 7330}
    out = []
    print(f"AO 0235+164: ecliptic latitude {ecl_lat(ra, dec):+.2f} deg")
    for utc0, quoted in (("2024-10-18T13:30:00", 0.37), ("2025-01-23T10:20:00", 5.5)):
        et, t = times(utc0, np.arange(0, 1201, 300.0))
        r_moon, rot = moon(et)
        mid = len(et) // 2
        sep = np.rad2deg(np.arccos(r_moon @ s / np.linalg.norm(r_moon, axis=1)))
        u, v = uv(r_moon, ra, dec)
        print(f"\n{utc0} (+20 min); paper: ~{quoted} D_earth = {quoted * D_EARTH:.0f} km")
        print(f"  Moon-source angle seen from the geocentre {sep[0]:.2f} -> {sep[-1]:.2f} deg; geocentre - Moon centre projected "
              f"{np.hypot(u, v)[0]:.0f} -> {np.hypot(u, v)[-1]:.0f} km ({np.hypot(u, v)[mid] / D_EARTH:.2f} D_earth)")
        # every position the published orbit allows: node and mean anomaly unknown, perilune north or south
        cand = []
        for argp in (90.0, 270.0):
            for node in np.arange(0, 360, 5.0):
                for m0 in np.arange(0, 360, 2.0):
                    el = dict(QQ2, argp=argp, node=node, m0=m0)
                    p, d = orbiter(el, et[mid:mid + 1], r_moon[mid:mid + 1])
                    cand.append((argp, node, m0, p[0], bool(blocked(p, r_moon[mid:mid + 1], moon_radius(), s)[0])))
        pos = np.array([c[3] for c in cand])
        free = ~np.array([c[4] for c in cand])
        argp = np.array([c[0] for c in cand])
        row = dict(utc=utc0, quoted=quoted, centre=float(np.hypot(u, v)[mid] / D_EARTH), stations={})
        for name, cdp in sta.items():
            ps = earth_station(station_xyz(cdp), t)
            up = earth_sees(ps, r_moon, s, 0.0)
            el_deg = elevation(ps / np.linalg.norm(ps, axis=1, keepdims=True), s)
            uc, vc = uv(r_moon - ps, ra, dec)
            uq, vq = uv(pos - ps[mid], ra, dec)
            bq = np.hypot(uq, vq) / D_EARTH
            row["stations"][name] = dict(elev=float(el_deg[mid]), to_centre=float(np.hypot(uc, vc)[mid] / D_EARTH),
                                         lo=float(bq[free].min()), hi=float(bq[free].max()), med=float(np.median(bq[free])),
                                         lo_s=float(bq[free & (argp == 90)].min()), hi_s=float(bq[free & (argp == 90)].max()))
            r = row["stations"][name]
            print(f"  {name:8s} elevation {el_deg[mid]:5.1f} deg, Moon limb clear: {bool(up.all())};  to Moon centre {r['to_centre']:.2f} D;  "
                  f"to Queqiao-2, any orbital phase: {r['lo']:.2f}-{r['hi']:.2f} D (median {r['med']:.2f}); apolune south only: {r['lo_s']:.2f}-{r['hi_s']:.2f} D")
        # fraction of the allowed orbit positions that reproduce the quoted value on all three baselines
        ok = free.copy()
        tol = 0.15 * quoted + 0.15       # "~" in the paper: 15 per cent plus the 0.15 D spread between the three stations
        for name, cdp in sta.items():
            ps = earth_station(station_xyz(cdp), t)[mid]
            uq, vq = uv(pos - ps, ra, dec)
            ok &= np.abs(np.hypot(uq, vq) / D_EARTH - quoted) < tol
        row["frac_match"] = float(ok.sum() / free.sum())
        row["frac_blocked"] = float(1 - free.mean())
        print(f"  orbit positions with the source hidden by the Moon: {row['frac_blocked']:.1%}; of the rest, {row['frac_match']:.1%} "
              f"give {quoted} +- {tol:.2f} D on all three baselines")
        out.append(row)
    # Chang'e-6 near Sun-Earth L2, same day, "about 12 Earth diameters" on Queqiao-2 - Tianma: position not published
    et, t = times("2024-10-18T13:40:00", [0.0])
    r_moon, _ = moon(et)
    sun = np.array(sp.spkpos("SUN", et, "J2000", "NONE", "EARTH")[0])[0]
    ang = np.rad2deg(np.arccos(-sun @ r_moon[0] / np.linalg.norm(sun) / np.linalg.norm(r_moon[0])))
    need = np.rad2deg(np.arcsin(12 * D_EARTH / np.linalg.norm(r_moon[0])))
    print(f"\nChang'e-6 (near-field, position not published): 12 D needs the target {need:.1f} deg from the Earth-Moon line "
          f"(far-field formula); the anti-Sun point was {ang:.1f} deg from the Moon. Not reproducible, not contradicted.")
    return out


def selfcheck():
    et, t = times("2028-03-01T00:00:00", np.arange(0, 27.4 * 86400, 3600.0))
    r_moon, rot = moon(et)
    d = np.linalg.norm(r_moon, axis=1)
    assert 355000 < d.min() < 371000 and 404000 < d.max() < 407500, (d.min(), d.max())
    p, z = surface_site(0, 0, r_moon, rot)
    assert np.allclose(np.linalg.norm(p - r_moon, axis=1), moon_radius())
    earth_el = elevation(z, np.zeros(3)) if False else np.rad2deg(np.arcsin(np.einsum("ti,ti->t", z, -p / np.linalg.norm(p, axis=1, keepdims=True))))
    assert earth_el.min() > 79, earth_el.min()          # the sub-Earth point librates by < 8.2 deg (+1 deg parallax)
    ps = earth_station(station_xyz(7203), t)
    assert abs(np.linalg.norm(ps, axis=1) - np.linalg.norm(station_xyz(7203))).max() < 1e-6
    assert abs(np.rad2deg(np.arcsin(ps[:, 2] / np.linalg.norm(ps, axis=1))) - 50.34).max() < 0.2   # Effelsberg geocentric latitude
    # (u, v) of a baseline along the source direction must vanish; and |b|^2 = u^2 + v^2 + w^2
    ra, dec = 123.0, -37.0
    u, v = uv(unit(ra, dec)[None] * 7.0, ra, dec)
    assert abs(u[0]) < 1e-12 and abs(v[0]) < 1e-12
    pq, dq = orbiter(QQ2, et[:25], r_moon[:25])
    rq = np.linalg.norm(dq, axis=1)
    assert abs(rq.min() - (moon_radius() + 300)) < 1 and np.allclose(dq[0], dq[24], atol=1.0), (rq.min(), dq[0] - dq[24])
    lat = np.rad2deg(np.arcsin((dq @ rot[0])[:, 2] / rq))      # perilune at the northern end of the orbit
    assert abs(lat[0] - 61.8) < 0.1
    print(f"selfcheck ok: Moon distance {d.min():.0f}-{d.max():.0f} km, Earth elevation at (0,0) >= {earth_el.min():.1f} deg, "
          f"Queqiao-2-like orbit: a = {(rq.min() + rq.max()) / 2:.0f} km, apolune altitude {rq.max() - moon_radius():.0f} km")


if __name__ == "__main__":
    load_kernels()
    selfcheck()
    lovex()
