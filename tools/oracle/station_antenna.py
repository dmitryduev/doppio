#!/usr/bin/env python3
"""Oracle for the doppio-station antenna terms, from the raw IVS files and the per-mount closed
formulas (spherical trigonometry via ERFA ae2hd), independent of the fixed-axis-vector
formulation used in Rust.

* axis-offset projection sqrt(1 - (s.f)^2): AZEL cos(el); EQUA cos(dec); XY-north
  sqrt(1 - cos^2(el) cos^2(az)); XY-east sqrt(1 - cos^2(el) sin^2(az)); RICHMOND an equatorial
  mount for latitude 39.06 deg, 0.12 deg west of north;
* thermal deformation, Nothnagel (2009): the amount by which the wavefront arrives EARLIER,
  dtau = (1/c)[g_f dT_f h_f sin(el) + dT_a (g_p h_p sin(el) + g_ao AO proj + g_v h_v - F g_s h_s)],
  F = 0.9 prime / 1.8 secondary focus; the station arrival-time increment is -dtau;
* gravitational deformation: scipy cubic spline through the IVS table (mm * 3.336 = ps).

Output: crates/doppio-station/tests/fixtures/antenna.json
Run: .venv/bin/python -I tools/oracle/station_antenna.py
"""
import json
import math
from pathlib import Path

import erfa
import numpy as np
from scipy.interpolate import CubicSpline

ROOT = Path(__file__).resolve().parents[2]
DL = ROOT / ".notes/downloads/ivs"
OUT = ROOT / "crates/doppio-station/tests/fixtures/antenna.json"
C = 299792458.0
rng = np.random.default_rng(7)


def projection(mount, lat, az, el):
    if mount == "MO_AZEL":
        return math.cos(el)
    if mount == "MO_EQUA":
        _, dec = erfa.ae2hd(az, el, lat)
        return math.cos(dec)
    if mount == "MO_XYNO":
        return math.sqrt(1 - (math.cos(el) * math.cos(az)) ** 2)
    if mount == "MO_XYEA":
        return math.sqrt(1 - (math.cos(el) * math.sin(az)) ** 2)
    if mount == "MO_RICH":
        phi0, dl = math.radians(39.06), math.radians(-0.12)
        return math.sqrt(1 - (math.sin(el) * math.sin(phi0) + math.cos(el) * math.cos(phi0) * math.cos(az - dl)) ** 2)
    raise ValueError(mount)


info = {}
for l in open(DL / "antenna-info.txt", encoding="latin-1"):
    if l.startswith("ANTENNA_INFO"):
        f = l.split()
        info[f[1]] = dict(focus=f[2], mount=f[3], v=[float(x) for x in f[6:]])

LAT = {"EFLSBERG": 50.5248, "HARTRAO": -25.8897, "HOBART26": -42.8036, "WESTFORD": 42.6129, "RICHMOND": 25.6138,
       "GILCREEK": 64.9784, "ONSALA60": 57.3958, "MEDICINA": 44.5205, "YEBES40M": 40.5247}
cases = []
for name, latd in LAT.items():
    a = info[name]
    t0, _, _, _, _, hf, _, gf, hp, gp, ao, gao, hv, gv, hs, gs = a["v"]
    F = 0.9 if a["focus"] == "FO_PRIM" else 1.8
    lat = math.radians(latd)
    for _ in range(5):
        az, el = rng.uniform(0, 2 * math.pi), rng.uniform(math.radians(5), math.radians(89))
        t_ant, t_fnd = t0 + rng.uniform(-20, 20), t0 + rng.uniform(-20, 20)  # deg C
        proj = projection(a["mount"], lat, az, el)
        earlier = (gf * (t_fnd - t0) * hf * math.sin(el)
                   + (t_ant - t0) * (gp * hp * math.sin(el) + gao * ao * proj + gv * hv - F * gs * hs)) / C
        cases.append(dict(station=name, mount=a["mount"], lat=lat, az=az, el=el, axis_offset=ao, projection=proj,
                          axis_offset_delay=-ao / C * proj, temp_antenna_k=t_ant + 273.15, temp_foundation_k=t_fnd + 273.15,
                          thermal_delay=-earlier))

# gravitational deformation
blocks, cur = {}, None
for l in open(DL / "gravity_deform_model_v2023-01-24.txt", encoding="latin-1"):
    f = l.split()
    if not f or l.startswith("#") or f[0] in ("Version", "EPOCH"):
        continue
    if f[0][0].isalpha():
        cur = blocks.setdefault(f[0], dict(scale=float(f[2]), el=[], val=[]))
    else:
        cur["el"].append(float(f[0]))
        cur["val"].append(float(f[1]))
grav = []
for name in ("EFLSBERG", "ONSALA60", "YEBES40M", "WETTZELL", "MEDICINA"):
    b = blocks[name]
    spline = CubicSpline(b["el"], b["val"])  # not-a-knot
    natural = CubicSpline(b["el"], b["val"], bc_type="natural")
    for el in (b["el"][0], 5.31, 7.5, 17.77, 33.3, 45.5, 61.25, 80.1, 88.9, 90.0):
        if b["el"][0] <= el <= b["el"][-1]:
            grav.append(dict(station=name, el_deg=el, delay_s=float(spline(el)) * b["scale"] * 1e-12,
                             natural_minus_notaknot_s=float(natural(el) - spline(el)) * b["scale"] * 1e-12))
OUT.write_text(json.dumps(dict(cases=cases, gravity=grav), indent=1) + "\n")
print(f"wrote {OUT} ({OUT.stat().st_size} bytes); |natural - not-a-knot| max = "
      f"{max(abs(g['natural_minus_notaknot_s']) for g in grav) * 1e12:.4f} ps; Effelsberg 5.31 deg: "
      f"{next(g['delay_s'] for g in grav if g['station'] == 'EFLSBERG' and g['el_deg'] == 5.31) * 1e12:.1f} ps")
