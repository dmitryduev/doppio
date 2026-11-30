"""ERFA oracle for doppio-model::pointing::aberrate: relativistic stellar aberration (`erfa.ab`)
for random directions and observer velocities. `erfa.ab` also contains the Sun's potential at
the observer through `s` (Sun-observer distance, au); `s = 1e30` switches it off, leaving the pure
special-relativistic formula.

Run:  .venv/bin/python -I tools/oracle/model_pointing.py crates/doppio-model/tests/fixtures/aberration.json
"""
import json
import sys

import erfa
import numpy as np

C = 299792458.0
rng = np.random.default_rng(20131229)
cases = []
for i in range(40):
    p = rng.normal(size=3)
    p /= np.linalg.norm(p)
    # barycentric velocities of a ground station (30 km/s) and a few fast observers
    speed = 3.0e4 if i < 30 else rng.uniform(1e5, 3e7)
    v = rng.normal(size=3)
    v *= speed / np.linalg.norm(v)
    beta = v / C
    out = erfa.ab(p, beta, 1e30, np.sqrt(1.0 - beta @ beta))
    cases.append({"p": p.tolist(), "v": v.tolist(), "apparent": out.tolist()})
json.dump({"_generator": "tools/oracle/model_pointing.py (pyerfa %s, erfa.ab)" % erfa.__version__, "cases": cases},
          open(sys.argv[1], "w"), indent=1)
