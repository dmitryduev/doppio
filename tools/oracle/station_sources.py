#!/usr/bin/env python3
"""Oracle for the doppio-station source catalogue: an independent reading of the raw ICRF3 S/X
file with astropy (Angle parsing, sexagesimal -> radians), and the galactic-aberration proper
motion in its classical component form (mu_alpha*, mu_delta) with the Galactic centre direction
taken from astropy's Galactic -> ICRS transformation.

Output: crates/doppio-station/tests/fixtures/sources.json
Run: .venv/bin/python -I tools/oracle/station_sources.py
"""
import json
import math
from pathlib import Path

import astropy.units as u
import numpy as np
from astropy.coordinates import Angle, SkyCoord

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / ".notes/downloads/icrf3/icrf3sx.txt"
OUT = ROOT / "crates/doppio-station/tests/fixtures/sources.json"

rows = []
for l in open(SRC):
    if l.startswith("ICRF J"):
        f = l[40:].split()
        ra = Angle(f"{f[0]}h{f[1]}m{f[2]}s").radian
        # astropy needs the sign on the degrees field; '-00' keeps it as a string prefix
        dec = Angle(f"{f[3]}d{f[4]}m{f[5]}s").radian
        rows.append(dict(icrf=l[5:21], iers=l[25:33].strip(), defining=l[35] == "D", ra=float(ra), dec=float(dec), neg0=f[3] == "-00"))
assert len(rows) == 4536
sample = [r for i, r in enumerate(rows) if i % 40 == 0 or r["neg0"]]
assert all(r["dec"] < 0 for r in rows if r["neg0"])

gc = SkyCoord(l=0 * u.deg, b=0 * u.deg, frame="galactic").icrs
a_g, d_g = gc.ra.radian, gc.dec.radian
AMP = 5.8e-6 / 3600.0 * math.pi / 180.0  # 5.8 uas/yr in rad/yr
dip = AMP * np.array([math.cos(a_g) * math.cos(d_g), math.sin(a_g) * math.cos(d_g), math.sin(d_g)])
YEARS = 12.0  # 2015.0 -> 2027.0 (Julian years)
ga = []
for r in sample[::6]:
    a, d = r["ra"], r["dec"]
    mu_a = -dip[0] * math.sin(a) + dip[1] * math.cos(a)  # mu_alpha * cos(delta)
    mu_d = -dip[0] * math.cos(a) * math.sin(d) - dip[1] * math.sin(a) * math.sin(d) + dip[2] * math.cos(d)
    a2, d2 = a + mu_a * YEARS / math.cos(d), d + mu_d * YEARS
    ga.append(dict(iers=r["iers"], dir=[math.cos(d2) * math.cos(a2), math.cos(d2) * math.sin(a2), math.sin(d2)],
                   shift_uas=math.hypot(mu_a, mu_d) * YEARS / AMP * 5.8))
OUT.write_text(json.dumps(dict(
    n_sources=len(rows), n_defining=sum(r["defining"] for r in rows),
    galactic_centre_deg=[math.degrees(a_g), math.degrees(d_g)], ga_years=YEARS,
    sources=sample, galactic_aberration=ga), indent=1) + "\n")
print(f"wrote {OUT} ({OUT.stat().st_size} bytes); {len(sample)} sources, GC = {math.degrees(a_g):.5f}, {math.degrees(d_g):.5f} deg")
