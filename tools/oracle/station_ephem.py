#!/usr/bin/env python3
"""Real Sun/Moon/Earth states and a real ITRS->GCRS matrix for the doppio-station Site tests on
the day of the GR035 experiment (2013-12-29, Duev et al. 2016), so that the tidal station
velocity and the legacy defects are quantified with actual geometry while `cargo test` stays
offline.

* BCRS states of the Sun (10), Moon (301) and Earth (399) relative to the SSB from DE440s
  (jplephem), every 900 s from 2013-12-28T23:00 to 2013-12-30T01:00 TDB [m, m/s];
* GCRS<-ITRS matrix at 2013-12-29T00:00 TT from ERFA c2t06a (IAU 2006/2000A, UT1 = UTC, C04 polar
  motion of that day) and the nominal rotation rate, for a uniformly rotating mock Earth.

Needs $DOPPIO_DATA/kernels/de440s.bsp (default: data at the repository root).
Output: crates/doppio-station/tests/fixtures/ephem_2013_363.json
Run: .venv/bin/python -I tools/oracle/station_ephem.py
"""
import json
import math
import os
from pathlib import Path

import erfa
import numpy as np
from jplephem.spk import SPK

ROOT = Path(__file__).resolve().parents[2]
DATA = Path(os.environ.get("DOPPIO_DATA", ROOT / "data"))
OUT = ROOT / "crates/doppio-station/tests/fixtures/ephem_2013_363.json"
pole = json.loads((ROOT / "crates/doppio-station/tests/fixtures/pole_tide.json").read_text())
gr035 = next(c for c in pole["cases"] if c["label"].startswith("GR035"))

MJD0, STEP, N = 56654, 900.0, 105  # 2013-12-28 = MJD 56654; start at 23:00
START_SEC = 23 * 3600.0
kernel = SPK.open(str(DATA / "kernels/de440s.bsp"))


def state(target, jd):
    """BCRS state of a body wrt the SSB [m, m/s]."""
    chain = {10: [(0, 10)], 399: [(0, 3), (3, 399)], 301: [(0, 3), (3, 301)]}[target]
    p, v = np.zeros(3), np.zeros(3)
    for c, t in chain:
        pp, vv = kernel[c, t].compute_and_differentiate(jd)
        p += pp
        v += vv
    return (p * 1e3).tolist() + (v * 1e3 / 86400.0).tolist()


bodies = {"sun": [], "moon": [], "earth": []}
for k in range(N):
    jd = 2400000.5 + MJD0 + (START_SEC + k * STEP) / 86400.0
    for name, code in (("sun", 10), ("moon", 301), ("earth", 399)):
        bodies[name].append(state(code, jd))

tt1, tt2 = 2400000.5 + 56655, 0.0  # 2013-12-29T00:00 TT
utc2 = -(35.0 + 32.184) / 86400.0  # TT - UTC = 67.184 s in 2013; UT1 := UTC
xp, yp = gr035["xp_arcsec"] * math.pi / 648000, gr035["yp_arcsec"] * math.pi / 648000
m0 = erfa.c2t06a(tt1, tt2, tt1, utc2, xp, yp).T  # ITRS -> GCRS
OUT.write_text(json.dumps(dict(
    kernel="de440s.bsp", start_mjd=MJD0, start_sec=START_SEC, step_s=STEP, bodies=bodies,
    m0_mjd=56655, m0_sec=0.0, m0=m0.tolist(), omega_rad_s=7.292115e-5, xp_rad=xp, yp_rad=yp)) + "\n")
print(f"wrote {OUT} ({OUT.stat().st_size} bytes)")
