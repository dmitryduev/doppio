#!/usr/bin/env python3
"""Oracle for the ITRS->GCRS rotation: pyerfa (ERFA 2.0.1 = SOFA 2023-10-11) at random epochs
1990-2035 with realistic EOP. Output: crates/doppio-earth/tests/fixtures/rotation.json

Run: .venv/bin/python -I tools/oracle/earth_rotation.py
"""
import json
import sys
from fractions import Fraction
from pathlib import Path

import erfa
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from earth_models import AS2R, DAY, ROOT, c2t, norm, tai_minus_utc  # noqa: E402



def era_exact_turns(day, sec):
    """Earth rotation angle in turns from the defining expression, in exact rational arithmetic."""
    tu = Fraction(day - 51544) - Fraction(1, 2) + Fraction(sec) / 86400  # UT1 days since J2000.0
    return float((Fraction("0.7790572732640") + Fraction("1.00273781191135448") * tu) % 1)


rng = np.random.default_rng(20261121)
cases = []
for _ in range(120):
    day = int(rng.integers(47892, 64693))  # 1990-01-01 .. 2035-12-31 (TT day)
    sec = float(rng.uniform(0.0, DAY))
    tt = (day, sec)
    # UT1 = TT - 32.184 - (TAI-UTC) + (UT1-UTC), |UT1-UTC| < 0.9 s
    ut1 = norm(day, sec - 32.184 - tai_minus_utc(min(day, 61000)) + float(rng.uniform(-0.9, 0.9)))
    xp = float(rng.uniform(-0.3, 0.3)) * AS2R
    yp = float(rng.uniform(0.1, 0.6)) * AS2R
    dx = float(rng.uniform(-0.5e-3, 0.5e-3)) * AS2R
    dy = float(rng.uniform(-0.5e-3, 0.5e-3)) * AS2R
    d1, d2 = 2400000.5 + day, sec / DAY
    xys06 = erfa.xys06a(d1, d2)
    xys00 = erfa.xys00a(d1, d2)
    cases.append(
        dict(
            tt=tt,
            ut1=ut1,
            xp=xp,
            yp=yp,
            dx=dx,
            dy=dy,
            xys06a=[float(v) for v in xys06],
            xys00a=[float(v) for v in xys00],
            era00=float(erfa.era00(2400000.5 + ut1[0], ut1[1] / DAY)),
            era_exact_turns=era_exact_turns(*ut1),
            sp00=float(erfa.sp00(d1, d2)),
            # full chain with celestial pole offsets, IAU 2006/2000A and IAU 2000A
            c2t_2006=c2t(xys06, tt, ut1, xp, yp, dx, dy).ravel().tolist(),
            c2t_2000=c2t(xys00, tt, ut1, xp, yp, dx, dy).ravel().tolist(),
            # ERFA's one-call routine (no celestial pole offsets)
            c2t06a=erfa.c2t06a(d1, d2, 2400000.5 + ut1[0], ut1[1] / DAY, xp, yp).ravel().tolist(),
        )
    )
out = ROOT / "crates/doppio-earth/tests/fixtures/rotation.json"
out.write_text(json.dumps(dict(source=f"pyerfa {erfa.__version__}", cases=cases)))
print(out, out.stat().st_size, "bytes")
