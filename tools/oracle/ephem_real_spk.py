#!/usr/bin/env python3
"""Oracle for doppio-ephem on real kernels: CSPICE states (spkgeo, geometric, J2000) from the DE kernels,
the ESA MEX/VEX orbit kernels of the 2012/2016 papers, ROB's MEX orbit, MAR097 and a Juno reconstruction.

Reads the kernels under $DOPPIO_DATA/kernels (default: data/kernels at the repository root) and writes
crates/doppio-ephem/tests/fixtures/real_spk.json. The Rust tests that use it skip when a kernel is absent.

Each case lists the kernels in doppio load order. CSPICE gets them in an order that yields the same
segment choice: satellite kernels that carry a copy of DE segments (MAR097) are furnished BEFORE the
planetary ephemeris, so the planetary ephemeris wins for the barycentres, which is what doppio's
`load_targets` achieves by not loading those segments at all.

Epochs are integer multiples of 1/16 s (exact in one double for |et| < 5e9 s), except in the case that
samples exactly on type-19 interval boundaries, where the first column is the boundary itself (a float, TDB
seconds past J2000; the JSON round-trips it exactly).
Also stores the DE405/DE421/DE440 sky offsets of the two papers, computed here with atan2/asin
(independently of the tangent-plane formula used in the Rust crate).

Run:  .venv/bin/python -I tools/oracle/ephem_real_spk.py
"""
import json
import math
import os
import random
import sys

import spiceypy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ephem_dafio import read_segments  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DATA = os.path.join(os.environ.get("DOPPIO_DATA", os.path.join(ROOT, "data")), "kernels")
OUT = os.path.join(ROOT, "crates", "doppio-ephem", "tests", "fixtures", "real_spk.json")
TICKS = 16
RNG = random.Random(405421440)
MAS = 180 / math.pi * 3600e3


def et_of(y, m, d, h=0.0):
    """TDB seconds past J2000 of a calendar date (Gregorian), exact for whole seconds."""
    a = (14 - m) // 12
    yy, mm = y + 4800 - a, m + 12 * a - 3
    jdn = d + (153 * mm + 2) // 5 + 365 * yy + yy // 4 - yy // 100 + yy // 400 - 32045
    return (jdn - 2451545) * 86400.0 - 43200.0 + h * 3600.0


def load(paths):
    sp.kclear()
    for p in paths:
        sp.furnsh(os.path.join(DATA, p))


def coverage(path, target):
    """List of (start, stop) coverage windows of target in an SPK."""
    cov = sp.spkcov(os.path.join(DATA, path), target)
    return [sp.wnfetd(cov, i) for i in range(sp.wncard(cov))]


def ticks_in(windows, n, extra=()):
    out = set()
    while len(out) < n:
        a, b = RNG.choice(windows)
        out.add(RNG.randint(math.ceil(a * TICKS), math.floor(b * TICKS)))
    for e in extra:
        if any(a <= e <= b for a, b in windows):
            out.add(int(e * TICKS))
    return sorted(out)


def states(pairs, ticks):
    rows = {}
    for tgt, ctr in pairs:
        rows[f"{tgt},{ctr}"] = [[t] + [float(v) * 1e3 for v in sp.spkgeo(tgt, t / TICKS, "J2000", ctr)[0]] for t in ticks]
    return rows


def main():
    cases = []
    mex_flyby = et_of(2013, 12, 29)   # GR035 (2016 paper)
    vex_em081c = et_of(2011, 3, 28)   # EM081c (2012 paper)

    def case(name, doppio_load, spice_load, pairs, ticks, needs=None):
        load(spice_load)
        cases.append(dict(name=name, load=doppio_load, pairs=states(pairs, ticks)))
        print(f"{name}: {len(pairs)} pairs x {len(ticks)} epochs")

    # ---- planetary ephemerides (type 2). de405.bsp from NAIF is a big-endian pre-N0052 file.
    planets = [(399, 0), (301, 399), (301, 3), (399, 3), (10, 0), (1, 0), (2, 0), (4, 0), (5, 0), (8, 0), (299, 399),
               (4, 399), (199, 10), (10, 399)]
    for kernel, y0, y1, n, pairs in (("de440s.bsp", 1900, 2100, 24, planets), ("de421.bsp", 1900, 2050, 12, planets[:8]),
                                     ("de405.bsp", 1950, 2050, 12, planets[:8])):
        t = ticks_in([(et_of(y0, 1, 1), et_of(y1, 1, 1))], n, extra=(mex_flyby, vex_em081c, mex_flyby + 3 * 3600.0,
                                                                   vex_em081c + 10 * 3600.0))
        case(kernel, [dict(file=kernel)], [kernel], pairs, t)

    # ---- ESA orbits, planetocentric (types 19, 18, 13), incl. epochs exactly on type-19 interval bounds
    mex = "esa/ORMM_T19_131201000000_01033.BSP"
    seg = read_segments(os.path.join(DATA, mex))[0]
    n = int(seg["data"][-1])
    bounds = seg["data"][len(seg["data"]) - 2 - (n + 1) - n // 100 - (n + 1):][:n + 1]
    t = ticks_in(coverage(mex, -41), 60, extra=[mex_flyby + 600.0 * i for i in range(-12, 13)])
    case("MEX ESOC orbit, type 19", [dict(file=mex)], [mex], [(-41, 499)], t)
    # epochs exactly on mini-segment interval boundaries (arbitrary doubles: stored as exact floats, not ticks)
    on_bounds = bounds[1:-1:60]
    cases.append(dict(name="MEX ESOC orbit, type 19, on interval boundaries", load=[dict(file=mex)], pairs={
        "-41,499": [[b] + [float(v) * 1e3 for v in sp.spkgeo(-41, b, "J2000", 499)[0]] for b in on_bounds]}))
    print(f"   ({len(on_bounds)} epochs exactly on interval boundaries, flag {seg['data'][-2]}, {n} mini-segments)")

    for vex, label in (("esa/ORVV_T19_110301000000_00357.BSP", "type 19"), ("esa/ORVV__110301000000_00357.BSP", "type 18")):
        t = ticks_in(coverage(vex, -248), 60, extra=[vex_em081c + 900.0 * i for i in range(-8, 9)])
        case(f"VEX ESOC orbit, {label}", [dict(file=vex)], [vex], [(-248, 299)], t)

    rob = "esa/MEX_ROB_130101_131231_001.BSP"
    win = coverage(rob, -41)
    t = ticks_in(win, 60, extra=[mex_flyby + 600.0 * i for i in range(-6, 7)] + [win[0][0], win[-1][1]])
    case("MEX ROB orbit, type 13", [dict(file=rob)], [rob], [(-41, 499)], t)

    # ---- Mars system (type 3) and full chains to the Earth and the SSB inside DE440
    mar = "esa/MAR097_030101_300101_V0001.BSP"
    t = ticks_in([(et_of(2004, 1, 1), et_of(2029, 1, 1))], 30, extra=(mex_flyby,))
    case("MAR097 Mars system, type 3", [dict(file=mar, targets=[499, 401, 402])], [mar],
         [(499, 4), (401, 4), (402, 4), (401, 499), (402, 401)], t)
    t = ticks_in(coverage(mex, -41), 12, extra=[mex_flyby + 3600.0 * i for i in range(-6, 19, 2)])
    case("MEX chain in DE440 with Mars centre from MAR097",
         [dict(file="de440s.bsp"), dict(file=mar, targets=[499, 401, 402]), dict(file=mex)],
         [mar, "de440s.bsp", mex], [(-41, 0), (-41, 399), (-41, 401), (499, 399)], t)
    vex = "esa/ORVV_T19_110301000000_00357.BSP"
    t = ticks_in(coverage(vex, -248), 12, extra=[vex_em081c + 3600.0 * i for i in range(0, 13, 2)])
    case("VEX chain in DE440", [dict(file="de440s.bsp"), dict(file=vex)], ["de440s.bsp", vex],
         [(-248, 0), (-248, 399), (299, 399)], t)

    # ---- JPL navigation reconstruction: type 1 (difference lines) + type 2, BIG-IEEE
    juno = "juno_rec_260416_260518_260522.bsp"
    t = ticks_in(coverage(juno, -61), 40)
    case("Juno reconstruction, type 1, big-endian", [dict(file=juno)], [juno],
         [(-61, 5), (599, 5), (501, 5), (-61, 599), (-61, 399)], t)

    # ---- sky offsets of the papers: (dRA cos(dec), dDec) [mas], geometric, geocentric
    def radec(tgt_kernel, earth_kernel, body, et):
        load([tgt_kernel])
        b = sp.spkgeo(body, et, "J2000", 0)[0][:3]
        load([earth_kernel])
        e = sp.spkgeo(399, et, "J2000", 0)[0][:3]
        r = [x - y for x, y in zip(b, e)]
        return math.atan2(r[1], r[0]), math.asin(r[2] / math.sqrt(sum(x * x for x in r)))

    def offset(a, b):
        return [(a[0] - b[0]) * math.cos(b[1]) * MAS, (a[1] - b[1]) * MAS]

    offsets = []
    for label, body, et in (("Mars 2013-12-29T03:00 TDB", 4, mex_flyby + 3 * 3600.0),
                            ("Venus 2011-03-28T10:00 TDB", 2, vex_em081c + 10 * 3600.0),
                            ("Venus 2010-08-23T12:00 TDB", 2, et_of(2010, 8, 23, 12.0))):
        ref = radec("de440s.bsp", "de440s.bsp", body, et)
        for bk in ("de405.bsp", "de421.bsp", "de440s.bsp"):
            for ek in ("de405.bsp", "de421.bsp", "de440s.bsp"):
                o = offset(radec(bk, ek, body, et), ref)
                offsets.append(dict(case=label, body=body, ticks=int(et * TICKS), body_eph=bk, earth_eph=ek,
                                    minus="de440s.bsp", offset_mas=o))
                if bk == ek or (bk, ek) == ("de405.bsp", "de421.bsp"):
                    print(f"   {label}: body {bk} / Earth {ek} minus DE440 = ({o[0]:+.4f}, {o[1]:+.4f}) mas")
    sp.kclear()
    out = {"generator": "tools/oracle/ephem_real_spk.py", "oracle": "CSPICE " + sp.tkvrsn("TOOLKIT") + " spkgeo",
           "units": "ticks of 1/16 s TDB past J2000; m; m/s", "ticks_per_second": TICKS, "cases": cases,
           "sky_offsets": offsets}
    with open(OUT, "w") as f:
        json.dump(out, f, separators=(",", ":"))
    print(f"-> {OUT} ({os.path.getsize(OUT)} B)")


if __name__ == "__main__":
    main()
