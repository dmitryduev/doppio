#!/usr/bin/env python3
"""Oracle for the pole tide, derived independently from first principles instead of the IERS
closed formulas: the perturbation of the centrifugal potential by polar motion,

    dV(r, theta, lambda) = -(Omega^2 r^2 / 2) sin(2 theta) (m1 cos(lambda) + m2 sin(lambda)),

is differentiated numerically (mpmath) and scaled with the Love/Shida numbers of the pole-tide
band, S_r = h2 dV/g, S_theta = (l2/g) d(dV)/d(theta), S_lambda = (l2/g) (1/sin theta) d(dV)/d(lambda)
(IERS Conventions 2010, eqs. 7.22-7.25; h2 = 0.6207, l2 = 0.0836, r = 6.378e6 m, g = 9.7803 m/s^2,
Omega = 7.292115e-5 rad/s). The IERS formulas round the resulting coefficients to 33 and 9 mm/arcsec
(exact: 33.27 and 8.96), so agreement is expected at the 1 % level - which pins down every sign,
the co-latitude and the m2 convention.

Also stores the IERS C04 polar motion (astropy's bundled table) at the epochs of the two PRIDE
papers, for quantifying the legacy pole-tide defect.

Output: crates/doppio-station/tests/fixtures/pole_tide.json
Run: .venv/bin/python -I tools/oracle/station_pole_tide.py
"""
import json
import math
from pathlib import Path

import mpmath as mp
import numpy as np
from astropy.time import Time
from astropy.utils import iers

OUT = Path(__file__).resolve().parents[2] / "crates/doppio-station/tests/fixtures/pole_tide.json"
OMEGA, R, G, H2, L2 = 7.292115e-5, 6.378e6, 9.7803, 0.6207, 0.0836
ARCSEC = math.pi / 648000.0

STATIONS = {  # ITRF2020-u2024 coordinates at 2020.0 [m]
    "ONSALA60": [3370605.6983, 711917.8218, 5349830.9711],
    "WETTZELL": [4075539.5161, 931735.6572, 4801629.5965],
    "HARTRAO": [5085442.7571, 2668263.9293, -2768696.6347],
    "KOKEE": [-5543837.8330, -2054566.4091, 2387852.6774],
    "SESHAN25": [-2831687.5787, 4675733.4318, 3275327.4488],
    "HOBART26": [-3950237.6192, 2522347.7349, -4311561.5974],
    "NYALES20": [1202462.4246, 252734.5707, 6237766.2917],
}


def secular_pole(mjd):
    t = 2000.0 + (mjd - 51544.5) / 365.25
    return (55.0 + 1.677 * (t - 2000.0)) * 1e-3, (320.5 + 3.460 * (t - 2000.0)) * 1e-3  # arcsec


def pole_tide(xyz, m1, m2):
    """m1, m2 in arcsec -> displacement [m] in ITRF, from the potential."""
    x, y, z = xyz
    theta = math.atan2(math.hypot(x, y), z)  # geocentric co-latitude
    lam = math.atan2(y, x)
    m1r, m2r = m1 * ARCSEC, m2 * ARCSEC
    dv = lambda th, la: -(OMEGA**2 * R**2 / 2) * mp.sin(2 * th) * (m1r * mp.cos(la) + m2r * mp.sin(la))  # noqa: E731
    s_r = H2 * float(dv(theta, lam)) / G
    s_th = L2 / G * float(mp.diff(lambda th: dv(th, lam), theta))
    s_la = L2 / G / math.sin(theta) * float(mp.diff(lambda la: dv(theta, la), lam))
    e_r = np.array([math.sin(theta) * math.cos(lam), math.sin(theta) * math.sin(lam), math.cos(theta)])
    e_th = np.array([math.cos(theta) * math.cos(lam), math.cos(theta) * math.sin(lam), -math.sin(theta)])  # south
    e_la = np.array([-math.sin(lam), math.cos(lam), 0.0])  # east
    return (s_r * e_r + s_th * e_th + s_la * e_la).tolist()


b = iers.IERS_B.open(iers.IERS_B_FILE)
cases = []
for label, date in [("EM081c (Duev+ 2012)", "2011-03-28T12:00:00"), ("GR035 (Duev+ 2016)", "2013-12-29T06:00:00"), ("now", "2026-06-01T00:00:00")]:
    t = Time(date, scale="utc")
    try:
        xp, yp = (v.to_value("arcsec") for v in b.pm_xy(t))
    except Exception:  # beyond the bundled C04: use Bulletin A
        xp, yp = (v.to_value("arcsec") for v in iers.IERS_A.open(iers.IERS_A_FILE).pm_xy(t))
    mjd_tt = t.tt.mjd
    xs, ys = secular_pole(mjd_tt)
    cases.append(dict(label=label, mjd_tt=mjd_tt, xp_arcsec=float(xp), yp_arcsec=float(yp),
                      stations={n: pole_tide(x, xp - xs, -(yp - ys)) for n, x in STATIONS.items()}))
# the spot case of the legacy notes: (xp - xs, yp - ys) = (+0.15, +0.20) arcsec at J2000.0
xs, ys = secular_pole(51544.5)
cases.append(dict(label="spot (xp-xs, yp-ys) = (0.15, 0.20) arcsec", mjd_tt=51544.5, xp_arcsec=xs + 0.15, yp_arcsec=ys + 0.20,
                  stations={n: pole_tide(x, 0.15, -0.20) for n, x in STATIONS.items()}))
OUT.write_text(json.dumps(dict(positions=STATIONS, cases=cases), indent=1) + "\n")
print(f"wrote {OUT} ({OUT.stat().st_size} bytes)")
for c in cases:
    print(c["label"], "xp,yp =", round(c["xp_arcsec"], 4), round(c["yp_arcsec"], 4),
          {n: [round(v * 1e3, 2) for v in d] for n, d in list(c["stations"].items())[:3]})
