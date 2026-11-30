#!/usr/bin/env python3
"""Oracle for doppio-ephem's analytic time ephemeris: geocentric TDB-TT from ERFA `dtdb`
(Fairhead & Bretagnon 1990 series, topocentric terms zero).

Writes crates/doppio-ephem/tests/fixtures/dtdb.json: rows [MJD day (TT), seconds of day, TDB-TT (s)].
The Rust side calls the same series through `sofars` with the same two-part date
(2400000.5 + day, sec / 86400), so the comparison checks the port, term by term, to rounding.

Run:  .venv/bin/python -I tools/oracle/ephem_dtdb.py
"""
import json
import os
import random

import erfa

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ROOT, "crates", "doppio-ephem", "tests", "fixtures", "dtdb.json")
rng = random.Random(1990)
epochs = [(51544, 43200.0), (55648, 36000.0), (56655, 10800.0), (15020, 0.0), (88069, 86399.5)]
epochs += [(rng.randint(15020, 88069), rng.randint(0, 86400 * 1024 - 1) / 1024.0) for _ in range(200)]
rows = [[d, s, float(erfa.dtdb(2400000.5 + d, s / 86400.0, 0.0, 0.0, 0.0, 0.0))] for d, s in epochs]
# the SOFA/ERFA regression value (t_erfa_c.c), with site terms: guards the oracle itself
assert abs(erfa.dtdb(2448939.5, 0.123, 0.76543, 5.0123, 5525.242, 3190.0) - -0.1280368005936998991e-2) < 1e-15
with open(OUT, "w") as f:
    json.dump({"generator": "tools/oracle/ephem_dtdb.py", "oracle": f"pyerfa {erfa.__version__} dtdb(u = v = 0)",
               "units": "MJD day (TT), s of day, s", "rows": rows}, f, separators=(",", ":"))
print(f"{len(rows)} epochs -> {OUT} ({os.path.getsize(OUT)} B)")
