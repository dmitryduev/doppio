#!/usr/bin/env python3
"""Oracle for the solar-plasma model of doppio-media -> crates/doppio-media/tests/fixtures/plasma.json

    .venv/bin/python -I tools/oracle/media_plasma.py [data_dir]

Electron columns along straight rays between real solar-system positions (DE440 via jplephem, kernel
<data_dir>/kernels/de440s.bsp, default data_dir = $DOPPIO_DATA or ./data), integrated NUMERICALLY with
mpmath (30 digits, interval split at the closest approach) for
  * the inverse-square model  N = 5e6 (AU / r)^2  m^-3, and
  * Leblanc, Dulk & Bougeret (1998)  N = 3.3e5 x^-2 + 4.1e6 x^-4 + 8.0e7 x^-6  cm^-3, x = r / R_sun,
plus the Sun-observer-source angle and the impact parameter from plain vector algebra.
The Rust crate uses closed-form integrals; nothing is shared but the model definition and R_sun.
"""
import json
import os
import sys
from pathlib import Path

import mpmath as mp
import numpy as np
from jplephem.spk import SPK

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "crates/doppio-media/tests/fixtures/plasma.json"
AU = 149_597_870_700.0
R_SUN = 6.957e8
mp.mp.dps = 30


def density(model, r):
    x = R_SUN / r
    if model == "inverse_square":
        return 5e6 * (AU / r) ** 2
    return 3.3e11 * x**2 + 4.1e12 * x**4 + 8.0e13 * x**6


def column(model, obs, direction, length, sun):
    """Numerical line integral from the observer along `direction` over `length` (None = infinity)."""
    a = [mp.mpf(float(v)) for v in (obs - sun)]
    d = [mp.mpf(float(v)) for v in direction]
    s_ca = -sum(x * y for x, y in zip(a, d))  # along-ray coordinate of the closest approach

    def f(s):
        return density(model, mp.sqrt(sum((x + s * y) ** 2 for x, y in zip(a, d))))

    end = mp.inf if length is None else mp.mpf(float(length))
    pts = [mp.mpf(0)]
    if 0 < s_ca < end:
        pts.append(s_ca)
    if length is None:
        pts.append(max(s_ca, mp.mpf(0)) + 10 * AU)
    pts.append(end)
    return float(mp.quad(f, pts))


def main() -> None:
    data = Path(sys.argv[1] if len(sys.argv) > 1 else os.environ.get("DOPPIO_DATA", ROOT / "data"))
    k = SPK.open(str(data / "kernels/de440s.bsp"))

    def state(body, jd):  # BCRS position [m] and velocity [m/s]
        segs = [k[0, 3], k[3, 399]] if body == "earth" else [k[0, {"sun": 10, "mars": 4, "venus": 2, "jupiter": 5}[body]]]
        pv = [seg.compute_and_differentiate(jd) for seg in segs]
        return sum(p for p, _ in pv) * 1e3, sum(v for _, v in pv) * 1e3 / 86400.0

    def pos(body, jd):
        return state(body, jd)[0]

    def leblanc_column(target, jd):
        o, s, sun = pos("earth", jd), pos(target, jd), pos("sun", jd)
        length = float(np.linalg.norm(s - o))
        return column("leblanc", o, (s - o) / length, length, sun)

    cases = []
    for label, target, jd in [
        ("Mars at opposition 2014-04-08", "mars", 2456756.5),
        ("Mars, GR035 fly-by 2013-12-29", "mars", 2456655.8),
        ("Mars 2014-11-15", "mars", 2456976.5),
        ("Mars 2015-03-01", "mars", 2457082.5),
        ("Mars 2015-05-15", "mars", 2457157.5),
        ("Mars 2015-06-05", "mars", 2457178.5),
        ("Mars near conjunction 2015-06-12", "mars", 2457185.5),
        ("Venus near superior conjunction 2014-10-20", "venus", 2456950.5),
        ("Venus before inferior conjunction 2014-01-05", "venus", 2456662.5),
        ("Venus at greatest elongation 2013-11-01", "venus", 2456597.5),
        ("Jupiter 2014-01-05 (opposition)", "jupiter", 2456662.5),
    ]:
        o, s, sun = pos("earth", jd), pos(target, jd), pos("sun", jd)
        d = s - o
        length = float(np.linalg.norm(d))
        u = d / length
        a = o - sun
        cases.append({
            "label": label, "jd_tdb": jd, "observer": o.tolist(), "source": s.tolist(), "sun": sun.tolist(),
            "sep": float(np.arccos(np.dot(-a, u) / np.linalg.norm(a))),
            "impact": float(np.linalg.norm(np.cross(a, u))),
            "tec_inverse_square": column("inverse_square", o, u, length, sun),
            "tec_leblanc": column("leblanc", o, u, length, sun),
            # far field: the same direction continued to infinity (a background radio source)
            "direction": u.tolist(),
            "tec_far_inverse_square": column("inverse_square", o, u, None, sun),
            "tec_far_leblanc": column("leblanc", o, u, None, sun),
            # rate of the column: velocities for the Rust side, and the central difference of the
            # numerical integral over +-86.4 s along the true (curved) DE440 trajectories
            "observer_vel": state("earth", jd)[1].tolist(), "source_vel": state(target, jd)[1].tolist(), "sun_vel": state("sun", jd)[1].tolist(),
            "tec_rate_leblanc": (leblanc_column(target, jd + 0.001) - leblanc_column(target, jd - 0.001)) / 172.8,
        })  # fmt: skip
    out = {
        "_meta": {
            "generator": "tools/oracle/media_plasma.py",
            "units": "positions and impact in m, velocities in m/s (BCRS, DE440), sep in rad, tec in electrons/m^2, tec_rate in electrons/m^2/s",
            "models": "inverse_square: 5e6 m^-3 at 1 AU; leblanc: Leblanc et al. 1998; R_sun = 6.957e8 m",
        },
        "cases": cases,
    }
    OUT.write_text(json.dumps(out, indent=1) + "\n")
    print(f"wrote {OUT} ({OUT.stat().st_size} bytes)")
    for c in cases:
        print(f"  {c['label']:44s} SEP {np.degrees(c['sep']):7.2f} deg  p {c['impact'] / R_SUN:7.1f} Rs  r^-2 {c['tec_inverse_square'] / 1e16:8.1f} TECU"
              f"  Leblanc {c['tec_leblanc'] / 1e16:9.1f} TECU  far {c['tec_far_leblanc'] / 1e16:9.1f} TECU")  # fmt: skip


if __name__ == "__main__":
    main()
