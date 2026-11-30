#!/usr/bin/env python3
"""Oracle for doppio_media::refraction -> crates/doppio-media/tests/fixtures/refraction.json

    .venv/bin/python -I tools/oracle/media_refraction.py

* A, B from erfa.refco (pyerfa) at a radio wavelength (8.4 GHz = 35 690 um) for random meteorology.
  erfa.refco takes the relative humidity; the fixture also carries the corresponding water-vapour
  pressure (the saturation formula of the same routine, re-typed here) because the Rust API takes it.
* The exact bending for those A, B: the root Z_obs of  Z_obs + A tan Z_obs + B tan^3 Z_obs = Z_vacuum
  found with scipy.optimize.brentq (the Rust code takes one Newton step instead).
* "sbend": bending values of the legacy pypride `sbend` routine (Berman & Rockwell type model) quoted
  in .notes/legacy-propagation.md sect. 3.9, an unrelated model used as a percent-level sanity check.
"""
import json
import math
from pathlib import Path

import erfa
import numpy as np
from scipy.optimize import brentq

OUT = Path(__file__).resolve().parents[2] / "crates/doppio-media/tests/fixtures/refraction.json"
WL = 299792458.0 / 8.4e9 * 1e6  # um


def wvp_hpa(phpa, tc, rh):
    ps = 10 ** ((0.7859 + 0.03477 * tc) / (1 + 0.00412 * tc)) * (1 + phpa * (4.5e-6 + 6e-10 * tc * tc))
    return rh * ps / (1 - (1 - rh) * ps / phpa)


def exact_bending(a, b, el):
    zv = math.pi / 2 - el
    if zv == 0:
        return 0.0
    zo = brentq(lambda z: z + a * math.tan(z) + b * math.tan(z) ** 3 - zv, 0.0, zv, xtol=1e-15, rtol=1e-15)
    return zv - zo


def main() -> None:
    rng = np.random.default_rng(20261121)
    cases = []
    met = [(1013.25, 15.0, 0.5)] + [(rng.uniform(550, 1040), rng.uniform(-30, 40), rng.uniform(0, 1)) for _ in range(11)]
    for p, t, rh in met:
        a, b = (float(x) for x in erfa.refco(p, t, rh, WL))
        els = [10.0, 15.0, 20.0, 30.0, 45.0, 60.0, 80.0, 90.0]
        cases.append({"p_hPa": p, "T_C": t, "rh": rh, "wvp_hPa": wvp_hpa(p, t, rh), "refa": a, "refb": b,
                      "el_deg": els, "bending": [exact_bending(a, b, math.radians(e)) for e in els]})  # fmt: skip
    out = {
        "_meta": {"generator": "tools/oracle/media_refraction.py", "units": "rad unless suffixed"},
        "cases": cases,
        # T = 288.15 K, RH = 0.5, P = 760 mmHg: [el_deg, bending_rad]
        "sbend": [[5, 3.132333688e-03], [10, 1.694556618e-03], [20, 8.704798242e-04], [45, 3.132794909e-04]],
    }
    OUT.write_text(json.dumps(out, indent=1) + "\n")
    print(f"wrote {OUT} ({OUT.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
