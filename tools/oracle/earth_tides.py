#!/usr/bin/env python3
"""Oracle for the tidal EOP models: IERS Conventions reference test cases plus independent Python
evaluations (ERFA fundamental arguments) of the zonal, ocean-tide and libration models.
Output: crates/doppio-earth/tests/fixtures/tides.json

Run: .venv/bin/python -I tools/oracle/earth_tides.py
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import earth_models as em  # noqa: E402

rng = np.random.default_rng(7)
ref = json.loads((em.ROOT / ".notes/downloads/iers_testcases.json").read_text())
iers = {k: ref[k]["cases"] for k in ("FUNDARG", "RG_ZONT2", "ORTHO_EOP", "CNMTX", "PMSDNUT2", "UTLIBR")}

epochs = []
for _ in range(40):
    day = int(rng.integers(47892, 64693))
    sec = float(rng.uniform(0.0, em.DAY))
    tt = (day, sec)
    ut1 = em.norm(day, sec - float(rng.uniform(56.0, 72.0)))  # TT - UT1 of 1990-2035
    epochs.append((tt, ut1))

models = []
for tt, ut1 in epochs:
    zon = em.zonal(tt)
    ut1_mjd = ut1[0] + ut1[1] / em.DAY
    o = em.ortho(ut1_mjd)
    models.append(
        dict(
            tt=tt,
            ut1=ut1,
            args=em.tide_args(tt, ut1).tolist(),
            zonal=zon,
            desai=em.hf_eval(em.DESAI, tt, ut1),
            ut1_mjd=ut1_mjd,
            ortho=o[:3],
            libration=em.libration(tt, ut1),
        )
    )
out = em.ROOT / "crates/doppio-earth/tests/fixtures/tides.json"
out.write_text(json.dumps(dict(iers=iers, models=models)))
print(out, out.stat().st_size, "bytes")
