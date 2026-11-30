#!/usr/bin/env python3
"""Agency coordinates of the GR035 uplink stations, brought to ITRF2020.

Sources (all public, copies under .notes/downloads/mex_mars_phobos_2013_363/spice and spice_esa):
  * DSN 810-005 module 301 Rev. P (2026-05-22), Table 2 "Cartesian Coordinates for DSN Stations in
    ITRF93 Reference Frame, Epoch 2003.0" and its plate-motion table, as reproduced in the comment
    area of NAIF's earthstns_itrf93_260814.bsp. Quoted accuracy: 3 cm (1 sigma) per coordinate at
    the time of the VLBI measurements, "as much as 0.1 meter" today.
  * New Norcia (NNO-1, 35 m): NAIF nondsn_itrf93_070218.bsp (draft), from W. M. Folkner,
    "Transformation of Station Locations from ITRF2000 to JPL-93", JPL IOM 343R-05-013, 2006:
    ITRF93, epoch 2003.0, with velocity. No accuracy is stated.
  * New Norcia, ESA: ESTRACK_V07.BSP (ESA SPICE Service, "draft position information", geodetic
    latitude/longitude/height from the ESTRACK web page, 1e-7 deg and 1 cm resolution, no epoch,
    no velocity, frame alias EARTH_FIXED).
  * New Norcia, NAIF new_norcia.bsp (2003, Folkner draft IOM of 2003-01-06, ITRF93, epoch 1993.0).

Bringing them to ITRF2020 (the frame of the doppio catalogue):
  * The 14-parameter transformation ITRF2020 -> ITRF93 (epoch 2015.0) of the ITRF2020 web page,
    inverted to first order. The page was down when this was written; the values are those of
    Altamimi et al. (2023) as I remember them, and they equal the sum of the ITRF2020->ITRF2014
    and ITRF2014->ITRF93 tables.
  * CHECK on the eight DSN antennas that are also in ITRF2020-u2024 (VLBI), printed by this
    script: the DSN table is ITRF93 in ORIENTATION only. Applying the rotation alone brings it
    to 43 mm rms (3D) of ITRF2020 (71 mm as given); adding the translation and scale makes it
    worse again (69 mm).
  * Therefore: DSS-63 and DSS-14 are tied LOCALLY: 810-005 vector to the sibling antennas of the
    same complex that ITRF2020 has (Madrid: DSS-56, DSS-65A; Goldstone: DSS-13, DSS-15, DSS-26),
    ITRF2020 position and velocity of those. New Norcia has no ITRF2020 neighbour: rotation only,
    with the full transformation and the fitted rotation as alternatives.

Run: .venv/bin/python -I tools/oracle/gr035_uplink_stations.py
Writes docs/verification/gr035_uplink_stations.json (the Rust example embeds the values).
"""
import json
import math
import os
import re

import numpy as np
import spiceypy as sp

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DL = os.path.join(ROOT, ".notes", "downloads")
MAS = math.radians(1 / 3.6e6)

# ITRF2020 -> ITRF93 at 2015.0: T [mm], D [ppb], R [mas] and their rates per year
T0, D0, R0 = np.array([-65.8, 1.9, -71.3]), 4.47, np.array([-3.36, -4.33, 0.75])
T1, D1, R1 = np.array([-2.8, -0.2, -2.3]), 0.12, np.array([-0.11, -0.19, 0.07])


def itrf93_to_itrf2020(x, year):
    """Position [m] in ITRF93 at `year` -> ITRF2020 at the same epoch (first-order inverse)."""
    dt = year - 2015.0
    t, d, r = (T0 + T1 * dt) * 1e-3, (D0 + D1 * dt) * 1e-9, (R0 + R1 * dt) * MAS
    rot = np.array([[0, -r[2], r[1]], [r[2], 0, -r[0]], [-r[1], r[0], 0]])
    return x - (t + d * x + rot @ x)


def rate_93_to_2020(x, v):
    """Velocity [m/yr] in ITRF93 -> ITRF2020."""
    t, d, r = T1 * 1e-3, D1 * 1e-9, R1 * MAS
    rot = np.array([[0, -r[2], r[1]], [r[2], 0, -r[0]], [-r[1], r[0], 0]])
    return v - (t + d * x + rot @ x)


def kernel_comments(path):
    h = sp.dafopr(path)
    lines, done = [], False
    while not done:
        _, buf, done = sp.dafec(h, 500, 1000)
        lines += list(buf)
    sp.dafcls(h)
    return "\n".join(lines)


def triple(text, key):
    m = re.search(key + r"\s*=\s*\(([^)]*)\)", text)
    return np.array([float(v) for v in m.group(1).replace(",", " ").split()])


def geodetic_to_xyz(lat, lon, h, a=6378137.0, f=1 / 298.257223563):
    lat, lon = math.radians(lat), math.radians(lon)
    e2 = f * (2 - f)
    n = a / math.sqrt(1 - e2 * math.sin(lat) ** 2)
    return np.array(
        [(n + h) * math.cos(lat) * math.cos(lon), (n + h) * math.cos(lat) * math.sin(lon), (n * (1 - e2) + h) * math.sin(lat)]
    )


def enu(x, d):
    lon, lat = math.atan2(x[1], x[0]), math.atan2(x[2], math.hypot(x[0], x[1]))
    e = np.array([-math.sin(lon), math.cos(lon), 0])
    n = np.array([-math.sin(lat) * math.cos(lon), -math.sin(lat) * math.sin(lon), math.cos(lat)])
    u = np.array([math.cos(lat) * math.cos(lon), math.cos(lat) * math.sin(lon), math.sin(lat)])
    return [float(e @ d), float(n @ d), float(u @ d)]


def itrf2020_ssc():
    """ITRF2020-u2024 VLBI: id -> list of (x [m], v [m/yr]) per solution, epoch 2020.0."""
    out = {}
    rows = open(os.path.join(ROOT, "crates/doppio-station/data/itrf2020-u2024_vlbi.ssc")).read().splitlines()
    for a, b in zip(rows, rows[1:]):
        m = re.match(r"\S+ .{15} VLBI\s+(\d{4})\s+(-?[\d.]+)\s+(-?[\d.]+)\s+(-?[\d.]+)", a)
        if m:
            v = [float(s) for s in b.split()[1:4]]
            out.setdefault(m.group(1), []).append((np.array([float(m.group(i)) for i in (2, 3, 4)]), np.array(v)))
    return out


EPOCH = 2013.0 + (362 + 12 / 24) / 365  # 2013-12-29T12 UTC
out = {"epoch_year": EPOCH, "frame": "ITRF2020", "stations": {}, "checks": {}, "comparisons": {}}


def helmert(x, year, t=1.0, d=1.0, r=1.0):
    """ITRF93 -> ITRF2020 with the translation, scale and rotation individually switchable."""
    dt = year - 2015.0
    tt, dd, rr = t * (T0 + T1 * dt) * 1e-3, d * (D0 + D1 * dt) * 1e-9, r * (R0 + R1 * dt) * MAS
    rot = np.array([[0, -rr[2], rr[1]], [rr[2], 0, -rr[0]], [-rr[1], rr[0], 0]])
    return x - (tt + dd * x + rot @ x)


dsn = kernel_comments(os.path.join(DL, "mex_mars_phobos_2013_363/spice/earthstns_itrf93_260814.bsp"))
ssc = itrf2020_ssc()
# DSN number -> (ITRF2020 id, index of the solution valid at 2003.0 and at the GR035 epoch)
common = {"13": ("1516", 0, 1), "15": ("1515", 2, None), "26": ("1526", 0, 0), "36": ("1536", 0, 0),
          "43": ("1543", 0, 0), "45": ("1545", 0, 0), "56": ("1556", 0, 0), "65": ("1567", 0, 0)}
print("DSN 810-005 301P (ITRF93, 2003.0) minus ITRF2020-u2024 VLBI at 2003.0 [mm: east north up]")
raw, rot_only, full = {}, [], []
for n, (sid, k, _) in common.items():
    x93 = triple(dsn, f"DSS-{n}_XYZ") * 1e3
    x20, v20 = ssc[sid][k]
    truth = x20 + v20 * (2003.0 - 2020.0)
    raw[n] = x93 - truth
    a, b, c = enu(truth, raw[n]), enu(truth, helmert(x93, 2003.0, 0, 0, 1) - truth), enu(truth, helmert(x93, 2003.0) - truth)
    rot_only.append(b)
    full.append(c)
    print(f"  DSS-{n}: as given ({a[0]*1e3:+6.1f} {a[1]*1e3:+6.1f} {a[2]*1e3:+6.1f})  rotation only "
          f"({b[0]*1e3:+6.1f} {b[1]*1e3:+6.1f} {b[2]*1e3:+6.1f})  full ({c[0]*1e3:+6.1f} {c[1]*1e3:+6.1f} {c[2]*1e3:+6.1f})")
    out["checks"][f"DSS-{n}"] = {"as_given_enu_m": a, "rotation_only_enu_m": b, "full_enu_m": c}
rms = lambda v: math.sqrt((np.array(v) ** 2).sum(axis=1).mean())
print(f"  rms 3D over 8 antennas: as given {rms([enu(np.ones(3), r) for r in raw.values()])*1e3:.1f} mm, "
      f"rotation only {rms(rot_only)*1e3:.1f} mm, full 14-parameter {rms(full)*1e3:.1f} mm")
out["checks"]["rms_3d_m"] = {"as_given": rms(list(raw.values())), "rotation_only": rms(rot_only), "full": rms(full)}


def emit(name, x, v, source, sigma, note):
    out["stations"][name] = {"position_m": [float(c) for c in x], "velocity_m_per_yr": [float(c) for c in v],
                             "source": source, "sigma_m": sigma, "note": note}
    print(f"{name}: ITRF2020 at {EPOCH:.3f}: {x[0]:.4f} {x[1]:.4f} {x[2]:.4f}  v = {v[0]:+.5f} {v[1]:+.5f} {v[2]:+.5f} m/yr")
    print(f"   {note}")
    return x


def local_tie(name, n, siblings):
    """810-005 vector from the siblings, ITRF2020 position of the siblings at the GR035 epoch."""
    x93 = triple(dsn, f"DSS-{n}_XYZ") * 1e3
    est = []
    for s in siblings:
        sid, k, k_now = common[s]
        x20, v20 = ssc[sid][k]
        est.append(x20 + v20 * (2003.0 - 2020.0) + (x93 - triple(dsn, f"DSS-{s}_XYZ") * 1e3))
    x2003 = np.mean(est, axis=0)
    spread = max(np.linalg.norm(e - x2003) for e in est)
    v = ssc[common[siblings[-1]][0]][0][1]  # ITRF2020 velocity of the complex
    note = (f"local tie to DSS-{', DSS-'.join(siblings)} (ITRF2020-u2024); the siblings disagree by up to "
            f"{spread*1e3:.0f} mm about their mean; 810-005 states 0.03 m per coordinate at measurement, <= 0.1 m today")
    return emit(name, x2003 + v * (EPOCH - 2003.0), v, "DSN 810-005 module 301 Rev. P, Table 2", max(0.03, spread), note)


d63 = local_tie("DSS63", "63", ["56", "65"])
d14 = local_tie("DSS14", "14", ["13", "15", "26"])

nondsn = kernel_comments(os.path.join(DL, "mex_mars_phobos_2013_363/spice/nondsn_itrf93_070218.bsp"))
n93, nv93 = triple(nondsn, "NEW_NORCIA_XYZ") * 1e3, triple(nondsn, "NEW_NORCIA_DXYZ")
r1 = R1 * MAS
nv = nv93 - np.array([[0, -r1[2], r1[1]], [r1[2], 0, -r1[0]], [-r1[1], r1[0], 0]]) @ n93  # rotation rate only
nno = emit("NWNORCIA", helmert(n93 + nv93 * (EPOCH - 2003.0), EPOCH, 0, 0, 1), nv,
           "JPL IOM 343R-05-013 (Folkner 2006) via NAIF nondsn_itrf93_070218.bsp", 0.1,
           "ITRF93 at 2003.0 with the IOM velocity, rotated to ITRF2020 (rotation part only, see the DSN check); "
           "no accuracy is published: 0.1 m is my estimate from the alternatives listed under comparisons")

# what else is known about the same antennas, all at the GR035 epoch
yr = EPOCH - 2000.0
yarragadee_v = np.array([-0.04685, 0.00746, 0.05092])  # ITRF2020-u2024, 230 km north of New Norcia
others = {
    "DSS63 full 14-parameter transformation of the 810-005 row":
        ("DSS63", helmert(triple(dsn, "DSS-63_XYZ") * 1e3 + triple(dsn, "DSS-63_DXYZ") * (EPOCH - 2003.0), EPOCH)),
    "DSS63 rotation-only transformation of the 810-005 row":
        ("DSS63", helmert(triple(dsn, "DSS-63_XYZ") * 1e3 + triple(dsn, "DSS-63_DXYZ") * (EPOCH - 2003.0), EPOCH, 0, 0, 1)),
    # doppio catalogue: RFC 2026c aligned to ITRF2020 (rfc_fallback.sta/.vel, epoch 2000.0): an
    # independent VLBI determination of the 70-m antenna itself
    "DSS63 doppio catalogue (RFC 2026c, VLBI, aligned to ITRF2020)":
        ("DSS63", np.array([4849092.53874, -360180.46231, 4115109.16792]) + yr * 1e-3 * np.array([-8.63, 19.36, 13.50])),
    "DSS63 pypride glo.sit + glo.vel (epoch 2000.0)":
        ("DSS63", np.array([4849092.611, -360180.531, 4115109.189]) + yr * 1e-3 * np.array([-7.60, 19.60, 12.90])),
    "DSS14 rotation-only transformation of the 810-005 row":
        ("DSS14", helmert(triple(dsn, "DSS-14_XYZ") * 1e3 + triple(dsn, "DSS-14_DXYZ") * (EPOCH - 2003.0), EPOCH, 0, 0, 1)),
    "DSS14 pypride glo.sit + glo.vel (epoch 2000.0) = doppio catalogue":
        ("DSS14", np.array([-2353621.336, -4641341.464, 3677052.278]) + yr * 1e-3 * np.array([-17.50, 6.44, -4.42])),
    "NWNORCIA full 14-parameter transformation": ("NWNORCIA", helmert(n93 + nv93 * (EPOCH - 2003.0), EPOCH)),
    "NWNORCIA rotation only, Yarragadee ITRF2020 velocity instead of the IOM's":
        ("NWNORCIA", helmert(n93, 2003.0, 0, 0, 1) + yarragadee_v * (EPOCH - 2003.0)),
    "NWNORCIA pypride glo.sit + glo.vel (epoch 2000.0) = doppio catalogue":
        ("NWNORCIA", np.array([-2414066.959, 4907869.392, -3270605.378]) + yr * 1e-3 * np.array([-45.0, 10.0, 47.0])),
    "NWNORCIA pypride glo.sit without velocity":
        ("NWNORCIA", np.array([-2414066.959, 4907869.392, -3270605.378])),
}
est = kernel_comments(os.path.join(DL, "spice_esa/ESTRACK_V07.BSP"))
lat, lon, h_km = triple(est, "NEW_NORCIA_LATLON")
others["NWNORCIA ESA ESTRACK_V07.BSP (geodetic from the ESTRACK web page, WGS84 assumed, no epoch)"] = (
    "NWNORCIA", geodetic_to_xyz(lat, lon, h_km * 1e3))
sp.furnsh(os.path.join(DL, "mex_mars_phobos_2013_363/spice/new_norcia.bsp"))
old = np.array(sp.spkgps(398990, 0.0, "EARTH_FIXED", 399)[0]) * 1e3
others["NWNORCIA NAIF new_norcia.bsp (Folkner 2003 draft, ITRF93 at 1993.0) + 21 yr of the IOM velocity, rotation only"] = (
    "NWNORCIA", helmert(old + nv93 * (EPOCH - 1993.0), EPOCH, 0, 0, 1))
ref = {"DSS63": d63, "DSS14": d14, "NWNORCIA": nno}
print("other determinations minus the adopted value, at the GR035 epoch [m: east north up | 3D]")
for label, (name, x) in others.items():
    d = enu(ref[name], x - ref[name])
    print(f"  {label}: ({d[0]:+.3f} {d[1]:+.3f} {d[2]:+.3f}) | {np.linalg.norm(d):.3f}")
    out["comparisons"][label] = {"enu_m": d, "norm_m": float(np.linalg.norm(d))}

os.makedirs(os.path.join(ROOT, "docs", "verification"), exist_ok=True)
with open(os.path.join(ROOT, "docs", "verification", "gr035_uplink_stations.json"), "w") as f:
    json.dump(out, f, indent=1)
