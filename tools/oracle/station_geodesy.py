#!/usr/bin/env python3
"""Oracle for doppio-station geodesy: ERFA gc2gd/gd2gc on GRS80 (ellipsoid id 2), 40-digit mpmath
geodetic coordinates (exact; verified by the forward transformation), and azimuth/
elevation through ERFA's spherical-trigonometry routine hd2ae (independent of the ENU-matrix
formulation used in Rust).

Output: crates/doppio-station/tests/fixtures/geodesy.json
Run: .venv/bin/python -I tools/oracle/station_geodesy.py
"""
import json
import math
from pathlib import Path

import erfa
import mpmath as mp
import numpy as np

OUT = Path(__file__).resolve().parents[2] / "crates/doppio-station/tests/fixtures/geodesy.json"
rng = np.random.default_rng(20261121)

points = [
    [3370605.6983, 711917.8218, 5349830.9711],  # ONSALA60
    [4075539.5161, 931735.6572, 4801629.5965],  # WETTZELL
    [5085442.7571, 2668263.9293, -2768696.6347],  # HARTRAO
    [-5543837.8330, -2054566.4091, 2387852.6774],  # KOKEE
    [-2414066.959, 4907869.392, -3270605.378],  # NWNORCIA
    [0.0, 0.0, 6356752.3141],  # north pole, on the ellipsoid
    [0.0, 0.0, -6400000.0],  # south pole, 43 km up
    [6378137.0, 0.0, 0.0],
    [1.0e-3, 0.0, 6356752.0],
    [-2.0e7, 1.5e7, 1.0e7],  # GNSS altitude
    [3.0e6, -2.0e6, 4.0e6],  # 1 km below... a deep point
]
for _ in range(40):
    lon, lat = rng.uniform(-math.pi, math.pi), math.asin(rng.uniform(-1, 1))
    points.append([float(v) for v in erfa.gd2gc(2, lon, lat, rng.uniform(-5000.0, 9000.0))])



def exact(p):
    """Geodetic coordinates to 40 digits: converged fixed-point iteration, verified by the exact
    forward transformation (ERFA's single-iteration gc2gd is only good to 4e-5 m at GNSS altitude
    and 9e-6 m at 1000 km depth, so it cannot serve as the oracle there)."""
    mp.mp.dps = 40
    a, f = mp.mpf(6378137), 1 / mp.mpf("298.257222101")
    e2 = f * (2 - f)
    x, y, z = (mp.mpf(v) for v in p)
    rho = mp.sqrt(x * x + y * y)
    lat = mp.atan2(z, rho * (1 - e2))
    for _ in range(80):
        n = a / mp.sqrt(1 - e2 * mp.sin(lat) ** 2)
        lat = mp.atan2(z + e2 * n * mp.sin(lat), rho)
    s, c = mp.sin(lat), mp.cos(lat)
    n = a / mp.sqrt(1 - e2 * s * s)
    h = rho * c + z * s - a * mp.sqrt(1 - e2 * s * s)
    assert abs((n + h) * c - rho) < mp.mpf("1e-25") and abs((n * (1 - e2) + h) * s - z) < mp.mpf("1e-25")
    return float(lat), float(h)


gc2gd = []
for p in points:
    lon, lat, h = erfa.gc2gd(2, p)
    xlat, xh = exact(p)
    gc2gd.append(dict(xyz=p, lon=float(lon), lat=float(lat), height=float(h), exact_lat=xlat, exact_height=xh))

azel = []
for p in points[:5]:
    lon, lat, _ = erfa.gc2gd(2, p)
    for _ in range(8):
        d = rng.normal(size=3)
        d /= np.linalg.norm(d)
        # local hour angle and declination of the ITRS direction, then ERFA spherical trigonometry
        ha = lon - math.atan2(d[1], d[0])
        dec = math.asin(d[2])
        az, el = erfa.hd2ae(ha, dec, lat)
        azel.append(dict(xyz=p, dir_itrs=d.tolist(), az=float(az), el=float(el)))

OUT.write_text(json.dumps(dict(ellipsoid="GRS80 (ERFA id 2)", gc2gd=gc2gd, azel=azel), indent=1) + "\n")
print(f"wrote {OUT} ({OUT.stat().st_size} bytes)")
