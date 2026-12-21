#!/usr/bin/env python3
"""Oracle for the doppio-ephem SPK reader: tiny synthetic kernels of every supported type.

Writes (under crates/doppio-ephem/tests/):
  data/synthetic.bsp      types 2, 3, 8, 9, 12, 13, 18 written by CSPICE (spkw02 ... spkw18), plus precedence,
                          chain, ECLIPJ2000, unsupported-frame, unsupported-type and SSB-centered segments
  data/synthetic19.bsp    type 19 segments (CSPICE has no C writer exposed in spiceypy: built with ephem_dafio)
  data/synthetic_be.bsp   a selection of the above re-encoded BIG-IEEE
  data/synthetic_old.bsp  the same selection as a pre-N0052 'NAIF/DAF' big-endian file (like NAIF's de405.bsp)
  fixtures/synthetic_spk.json   states from CSPICE spkgeo (geometric, 'J2000'), converted to m and m/s

The node spacing is deliberately coarse (interpolation error of meters to kilometers), so that a wrong
window, a wrong record or a wrong boundary choice in the reader cannot hide below the test tolerance.
Epochs are integer multiples of 1/1024 s ("ticks"), exactly representable in a single double, so CSPICE
(one double of TDB seconds past J2000) and doppio (two-part epochs) see the same instant.

Run:  .venv/bin/python -I tools/oracle/ephem_synthetic_spk.py
"""
import json
import os
import random
import sys
from fractions import Fraction as F

import numpy as np
import spiceypy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ephem_dafio import read_segments, write_spk  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
TESTS = os.path.join(ROOT, "crates", "doppio-ephem", "tests")
TICKS = 1024
T0 = 410_000_000  # TDB seconds past J2000 (2012-12-29)
MU = 398600.4418  # km^3/s^2
RNG = random.Random(20261121)

# an eccentric Earth orbit (a ~ 20000 km, e ~ 0.35): 7.8 h period, strongly non-uniform motion
STATE0 = [9000.0, 9000.0, 3000.0, -4.6, 5.2, 2.9]


def orbit(et, shift=0.0):
    s = np.array(sp.prop2b(MU, STATE0, et - T0))
    s[:3] += shift
    return s


def accel(s):
    r = np.array(s[:3])
    return -MU * r / np.linalg.norm(r) ** 3


def unequal_epochs(n, lo=120, hi=420):
    out = [T0]
    for _ in range(n - 1):
        out.append(out[-1] + RNG.randint(lo, hi))
    return [float(e) for e in out]


def sample_ticks(first, last, nodes, n_random=24):
    """Tick values inside [first, last]: random, on nodes, next to both ends, between edge nodes."""
    lo, hi = int(first * TICKS), int(last * TICKS)
    t = {lo, hi, lo + 1, hi - 1}
    t.update(RNG.randint(lo, hi) for _ in range(n_random))
    inside = [e for e in nodes if first <= e <= last]
    for e in inside[:4] + inside[-4:] + inside[len(inside) // 2:len(inside) // 2 + 2]:
        t.add(int(e * TICKS))
    for a, b in list(zip(inside, inside[1:]))[:5] + list(zip(inside, inside[1:]))[-5:]:
        t.add(int((a + b) / 2 * TICKS) + 3)   # near mid-interval
        t.add(int((a + b) / 2 * TICKS))       # exactly mid-interval for integer nodes (odd-window tie)
    return sorted(x for x in t if lo <= x <= hi)


def exact_window(seg, t, hermite):
    """Exact (rational arithmetic) type 9/13 interpolation at t (a Fraction): the polynomial through the
    window that the SPK Required Reading prescribes, evaluated without any rounding. Returns 6 Fractions (km, km/s)."""
    d = seg["data"]
    w, n = int(d[-2]) + 1, int(d[-1])
    ep = [F(e) for e in d[6 * n:7 * n]]
    st = [[F(v) for v in d[6 * i:6 * i + 6]] for i in range(n)]
    low = max(sum(1 for e in ep if e < t), 1) - 1
    assert w % 2 == 0
    first = min(max(low - (w - 1) // 2, 0), n - w)
    xs, ys = ep[first:first + w], st[first:first + w]
    if not hermite:
        out = []
        for c in range(6):
            tot = F(0)
            for i in range(w):
                li = F(1)
                for j in range(w):
                    if j != i:
                        li *= (t - xs[j]) / (xs[i] - xs[j])
                tot += ys[i][c] * li
            out.append(tot)
        return out
    out = [None] * 6
    for c in range(3):
        # Newton divided differences on doubled nodes
        z = [x for x in xs for _ in (0, 1)]
        q = [y[c] for y in ys for _ in (0, 1)]
        m = len(z)
        for k in range(1, m):
            for i in range(m - 1, k - 1, -1):
                if z[i] == z[i - k]:
                    q[i] = ys[i // 2][3 + c]
                else:
                    q[i] = (q[i] - q[i - 1]) / (z[i] - z[i - k])
        p, dp = q[m - 1], F(0)
        for i in range(m - 2, -1, -1):
            dp = dp * (t - z[i]) + p
            p = p * (t - z[i]) + q[i]
        out[c], out[3 + c] = p, dp
    return out


def main():
    os.makedirs(os.path.join(TESTS, "data"), exist_ok=True)
    os.makedirs(os.path.join(TESTS, "fixtures"), exist_ok=True)
    main_bsp = os.path.join(TESTS, "data", "synthetic.bsp")
    t19_bsp = os.path.join(TESTS, "data", "synthetic19.bsp")
    for p in (main_bsp, t19_bsp):
        if os.path.exists(p):
            os.remove(p)
    cases = []  # (name, kernel, target, center, first, last, nodes)

    h = sp.spkopn(main_bsp, "doppio-ephem synthetic", 0)

    # ---- types 2 and 3: Chebyshev fits of the orbit, 12 records of 1800 s, degree 10
    intlen, nrec, deg = 1800.0, 12, 10
    c2, c3 = [], []
    for i in range(nrec):
        mid = T0 + (i + 0.5) * intlen
        x = np.cos(np.pi * (np.arange(40) + 0.5) / 40)
        s = np.array([orbit(mid + xi * intlen / 2) for xi in x])
        co = [np.polynomial.chebyshev.chebfit(x, s[:, k], deg) for k in range(6)]
        c2.append(np.concatenate(co[:3]))
        c3.append(np.concatenate(co))
    last = T0 + nrec * intlen
    sp.spkw02(h, -1002, 399, "J2000", T0, last, "type 2", intlen, nrec, deg, np.concatenate(c2), T0)
    sp.spkw03(h, -1003, 399, "J2000", T0, last, "type 3", intlen, nrec, deg, np.concatenate(c3), T0)
    rec_edges = [T0 + i * intlen for i in range(nrec + 1)]
    cases += [("type 2", "synthetic.bsp", -1002, 399, T0, last, rec_edges),
              ("type 3", "synthetic.bsp", -1003, 399, T0, last, rec_edges)]

    # ---- types 8 / 12: equal steps (300 s)
    step = 300.0
    for typ, target, degree, n in ((8, -1008, 7, 40), (8, -1108, 4, 40), (12, -1012, 7, 40), (12, -1112, 5, 40)):
        nodes = [T0 + i * step for i in range(n)]
        states = [orbit(e) for e in nodes]
        writer = sp.spkw08 if typ == 8 else sp.spkw12
        name = f"type {typ} degree {degree}"
        writer(h, target, 399, "J2000", nodes[0], nodes[-1], name, degree, n, states, nodes[0], step)
        cases.append((name, "synthetic.bsp", target, 399, nodes[0], nodes[-1], nodes))

    # ---- types 9 / 13: unequal steps; one of each with > 100 states (epoch directory present)
    for typ, target, degree, n in ((9, -1009, 9, 130), (9, -1109, 6, 40), (13, -1013, 11, 230), (13, -1113, 5, 40)):
        nodes = unequal_epochs(n)
        states = [orbit(e) for e in nodes]
        writer = sp.spkw09 if typ == 9 else sp.spkw13
        name = f"type {typ} degree {degree}"
        writer(h, target, 399, "J2000", nodes[0], nodes[-1], name, degree, n, states, nodes)
        cases.append((name, "synthetic.bsp", target, 399, nodes[0], nodes[-1], nodes))

    # ---- type 9 stored in ECLIPJ2000 (reader must rotate to J2000)
    nodes = unequal_epochs(40)
    rot = sp.pxform("J2000", "ECLIPJ2000", 0.0)
    states = [np.concatenate([rot @ orbit(e)[:3], rot @ orbit(e)[3:]]) for e in nodes]
    sp.spkw09(h, -1209, 399, "ECLIPJ2000", nodes[0], nodes[-1], "type 9 ECLIPJ2000", 7, 40, states, nodes)
    cases.append(("type 9 in ECLIPJ2000", "synthetic.bsp", -1209, 399, nodes[0], nodes[-1], nodes))

    # ---- type 18: subtype 0 (12-element packets, window 6), subtype 1 (window 8), and a short
    #      segment (4 packets < window 6) that always uses a truncated window
    def packets0(nodes, shift=0.0):
        out = []
        for e in nodes:
            s = orbit(e, shift)
            out.append(np.concatenate([s[:3], s[3:], s[3:], accel(s)]))
        return out

    nodes = unequal_epochs(140)
    sp.spkw18(h, sp.stypes.SpiceSPK18Subtype.S18TP0, -1018, 399, "J2000", nodes[0], nodes[-1], "type 18 subtype 0",
              11, packets0(nodes), nodes)
    cases.append(("type 18 subtype 0", "synthetic.bsp", -1018, 399, nodes[0], nodes[-1], nodes))
    nodes = unequal_epochs(40)
    sp.spkw18(h, sp.stypes.SpiceSPK18Subtype.S18TP1, -1118, 399, "J2000", nodes[0], nodes[-1], "type 18 subtype 1",
              7, [orbit(e) for e in nodes], nodes)
    cases.append(("type 18 subtype 1", "synthetic.bsp", -1118, 399, nodes[0], nodes[-1], nodes))
    nodes = unequal_epochs(4)
    sp.spkw18(h, sp.stypes.SpiceSPK18Subtype.S18TP0, -1218, 399, "J2000", nodes[0], nodes[-1], "type 18 short",
              11, packets0(nodes), nodes)
    cases.append(("type 18 with fewer packets than the window", "synthetic.bsp", -1218, 399, nodes[0], nodes[-1], nodes))

    # ---- precedence inside one file: three overlapping segments for one target, shifted by 100 km each.
    #      SPICE: the last segment in the file that covers the epoch wins.
    for k, (a, b) in enumerate(((0, 6000), (3000, 9000), (0, 1500))):
        nodes = [float(T0 + a + 150 * i) for i in range((b - a) // 150 + 1)]
        sp.spkw09(h, -1300, 399, "J2000", nodes[0], nodes[-1], f"precedence {k}", 5, len(nodes),
                  [orbit(e, 100.0 * k) for e in nodes], nodes)
    cases.append(("precedence: last covering segment wins", "synthetic.bsp", -1300, 399, T0, T0 + 9000,
                  [float(T0 + x) for x in (0, 1500, 3000, 6000, 9000)]))

    # ---- chains: -2001 and -2002 ride on -2000, which orbits the Earth
    nodes = [float(T0 + 200 * i) for i in range(40)]
    sp.spkw13(h, -2000, 399, "J2000", nodes[0], nodes[-1], "chain hub", 7, 40, [orbit(e) for e in nodes], nodes)
    sp.spkw09(h, -2001, -2000, "J2000", nodes[0], nodes[-1], "chain leaf 1", 5, 40,
              [0.01 * orbit(e + 3000.0) for e in nodes], nodes)
    sp.spkw09(h, -2002, -2000, "J2000", nodes[0], nodes[-1], "chain leaf 2", 5, 40,
              [0.02 * orbit(e - 2000.0) for e in nodes], nodes)
    for name, tgt, ctr in (("chain: leaf to hub's centre", -2001, 399), ("chain: leaf to leaf via common hub", -2001, -2002),
                           ("chain: centre below target", 399, -2002), ("chain: hub to leaf", -2000, -2001)):
        cases.append((name, "synthetic.bsp", tgt, ctr, nodes[0], nodes[-1], nodes))

    # ---- things the reader must refuse loudly: a non-ICRF frame and an unsupported type (no oracle values)
    sp.spkw09(h, -1400, 399, "GALACTIC", nodes[0], nodes[-1], "frame 13", 5, 40, [orbit(e) for e in nodes], nodes)
    sp.spkw05(h, -1500, 399, "J2000", nodes[0], nodes[-1], "type 5", MU, 40, [orbit(e) for e in nodes], nodes)
    # ---- for the mixing guards: a "planetary" segment (EMB wrt SSB) and a spacecraft centered directly on the SSB
    sp.spkw09(h, 3, 0, "J2000", nodes[0], nodes[-1], "fake EMB wrt SSB", 5, 40, [1e4 * orbit(e) for e in nodes], nodes)
    sp.spkw09(h, -1600, 0, "J2000", nodes[0], nodes[-1], "spacecraft wrt SSB", 5, 40, [orbit(e) for e in nodes], nodes)
    sp.spkcls(h)

    # ---- type 19 (written with ephem_dafio; CSPICE reads it back below)
    def mini(subtype, window, nodes, shift):
        if subtype == 0:
            pk = packets0(nodes, shift)
        else:
            pk = [orbit(e, shift) for e in nodes]
        d = [v for p in pk for v in p] + list(nodes)
        d += [nodes[i] for i in range(99, ((len(nodes) - 1) // 100) * 100, 100)]
        return d + [float(subtype), float(window), float(len(nodes))]

    def type19(minis, bounds, flag):
        data, ptrs = [], []
        for m in minis:
            ptrs.append(float(len(data) + 1))
            data += m
        ptrs.append(float(len(data) + 1))
        n = len(minis)
        data += list(bounds) + [bounds[i] for i in range(99, (n // 100) * 100, 100)] + ptrs + [float(flag), float(n)]
        return data

    # three mini-segments describing three different (shifted) orbits, so the interval choice is visible;
    # the first has padding on both sides and > 100 packets (packet directory), the others none
    n1 = [float(T0 - 900 + 150 * i) for i in range(130)]         # T0-900 .. T0+18450
    b = [float(T0), float(T0 + 18000), float(T0 + 24000), float(T0 + 30000)]
    n2 = [b[1] + 200.0 * i for i in range(31)]                    # exactly b1 .. b2
    n3 = [b[2] + 250.0 * i for i in range(25)]                    # exactly b2 .. b3
    minis = [mini(0, 6, n1, 0.0), mini(1, 8, n2, 50.0), mini(2, 4, n3, 100.0)]
    segs = []
    for target, flag in ((-1019, 1), (-1119, 0)):
        segs.append(dict(target=target, center=399, frame=1, type=19, t0=b[0], t1=b[-1],
                         name=f"type 19 flag {flag}", data=type19(minis, b, flag)))
        cases.append((f"type 19 (subtypes 0, 1, 2; boundary flag {flag})", "synthetic19.bsp", target, 399, b[0], b[-1],
                      sorted(set(n1 + n2 + n3 + b))))
    # 120 short intervals (interval directory present), subtype 2 with window 2, each on its own shifted orbit
    bb = [float(T0 + 300 * i) for i in range(121)]
    many = [mini(2, 2, [bb[i], bb[i] + 150.0, bb[i + 1]], float(i)) for i in range(120)]
    segs.append(dict(target=-1319, center=399, frame=1, type=19, t0=bb[0], t1=bb[-1], name="type 19 120 intervals",
                     data=type19(many, bb, 1)))
    cases.append(("type 19 with an interval directory", "synthetic19.bsp", -1319, 399, bb[0], bb[-1], bb))
    write_spk(t19_bsp, segs)

    # ---- byte-order and header variants of a selection (one segment per type)
    keep = {-1002, -1003, -1008, -1109, -1012, -1113, -1218, -1118, -1119}
    sel = [s for s in read_segments(main_bsp) + read_segments(t19_bsp) if s["target"] in keep]
    write_spk(os.path.join(TESTS, "data", "synthetic_be.bsp"), sel, order=">")
    write_spk(os.path.join(TESTS, "data", "synthetic_old.bsp"), sel, order=">", old_header=True)

    # ---- oracle values
    out = {"generator": "tools/oracle/ephem_synthetic_spk.py", "oracle": "CSPICE " + sp.tkvrsn("TOOLKIT") + " spkgeo",
           "units": "ticks of 1/1024 s TDB past J2000; m; m/s", "ticks_per_second": TICKS, "cases": []}
    for kernel in ("synthetic.bsp", "synthetic19.bsp"):
        sp.kclear()
        sp.furnsh(os.path.join(TESTS, "data", kernel))
        for name, k, tgt, ctr, first, last, nodes in cases:
            if k != kernel:
                continue
            samples = []
            for t in sample_ticks(first, last, nodes):
                st, _ = sp.spkgeo(tgt, t / TICKS, "J2000", ctr)
                samples.append([t] + [float(v) * 1e3 for v in st])
            out["cases"].append(dict(name=name, kernel=kernel, target=tgt, center=ctr, samples=samples))
    # ---- who is right at the 1e-6 m level? Exact rational interpolation of the two highest-degree cases:
    #      the reader under test and CSPICE are both compared with it (the fixture stores exact - CSPICE).
    segs_main = {s["target"]: s for s in read_segments(main_bsp)}
    for c in out["cases"]:
        if c["target"] in (-1009, -1013):
            exact, worst = [], [0.0, 0.0]
            for smp in c["samples"]:
                e = exact_window(segs_main[c["target"]], F(smp[0], TICKS), c["target"] == -1013)
                row = [float(v * 1000) for v in e]
                exact.append([smp[0]] + row)
                worst[0] = max(worst[0], float(np.linalg.norm(np.array(row[:3]) - np.array(smp[1:4]))))
                worst[1] = max(worst[1], float(np.linalg.norm(np.array(row[3:]) - np.array(smp[4:]))))
            c["exact"] = exact
            c["cspice_minus_exact_max"] = worst
            print(f"  {c['name']}: max |CSPICE - exact| = {worst[0]:.2e} m, {worst[1]:.2e} m/s")

    # the variants must read identically in CSPICE (checks the writer, not the reader under test)
    variants = {}
    for variant in ("synthetic_be.bsp", "synthetic_old.bsp"):
        sp.kclear()
        sp.furnsh(os.path.join(TESTS, "data", variant))
        variants[variant] = []
        for c in out["cases"]:
            if c["target"] in keep and c["center"] == 399:
                for smp in c["samples"]:
                    st, _ = sp.spkgeo(c["target"], smp[0] / TICKS, "J2000", 399)
                    assert [float(v) * 1e3 for v in st] == smp[1:], (variant, c["name"])
                variants[variant].append(c["target"])
    out["variants"] = variants
    sp.kclear()
    path = os.path.join(TESTS, "fixtures", "synthetic_spk.json")
    with open(path, "w") as f:
        json.dump(out, f, separators=(",", ":"))
    n = sum(len(c["samples"]) for c in out["cases"])
    print(f"{len(out['cases'])} cases, {n} states -> {path} ({os.path.getsize(path)} B)")
    for p in ("synthetic.bsp", "synthetic19.bsp", "synthetic_be.bsp", "synthetic_old.bsp"):
        print(f"  {p}: {os.path.getsize(os.path.join(TESTS, 'data', p))} B")


if __name__ == "__main__":
    main()
