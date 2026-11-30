#!/usr/bin/env python3
"""Oracle for doppio-ephem's orbit models: KeplerOrbit, TabulatedOrbit (Horizons tables, CCSDS OEM) and the
legacy Lagrange-9 interpolation on real ESOC nodes.

Writes crates/doppio-ephem/tests/fixtures/orbits.json and tests/data/vex_em081c_{tdb,utc}.oem:

  kepler      CSPICE prop2b (two-body propagation of a state) and conics (state from elements), elliptic and
              hyperbolic cases
  horizons    CSPICE states of MEX wrt Mars from the ESOC kernel (ORMM_T19_131201000000_01033.BSP) at epochs
              between the nodes of the committed 1-minute Horizons table (tests/data/horizons_mex_20131229_1min.txt)
  oem         two CCSDS OEMs written here from CSPICE states of VEX wrt Venus (ORVV_T19_110301000000_00357.BSP)
              during EM081c: vex_em081c_tdb.oem (two segments tagged in TDB with a gap in between: HERMITE and
              LAGRANGE, degree 7) and vex_em081c_utc.oem (UTC tags, a usable span narrower than the nodes, a
              covariance block); UTC->TDB by ERFA (utctai, taitt, dtdb), not by SPICE (whose TDB-TT is a 2-term
              approximation, 30 us off). Both files are parsed back with the independent `oem` Python package
              to check that they are valid OEMs. Truth: CSPICE at intermediate TDB epochs.
  esoc_nodes  the raw ESOC orbit nodes (epochs, states) of VEX during EM081c (2011-03-28T08:00..12:30 TDB), in a
              stretch of the same evening that ESOC cut into many short blocks, at the VEX pericentre of that
              day and at the MEX pericentre of 2013-12-29, read from the type 18/19 packets, plus CSPICE truth
              between the nodes: quantifies what the legacy 9-point Lagrange interpolation of these nodes costs.

Run:  .venv/bin/python -I tools/oracle/ephem_orbits.py     (needs $DOPPIO_DATA/kernels)
"""
import bisect
import json
import math
import os
import random
import subprocess
import sys

import erfa
import numpy as np
import spiceypy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ephem_dafio import read_segments  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DATA = os.path.join(os.environ.get("DOPPIO_DATA", os.path.join(ROOT, "data")), "kernels")
TESTS = os.path.join(ROOT, "crates", "doppio-ephem", "tests")
TICKS = 1024
RNG = random.Random(2012)
MEX = os.path.join(DATA, "esa", "ORMM_T19_131201000000_01033.BSP")
VEX = os.path.join(DATA, "esa", "ORVV_T19_110301000000_00357.BSP")
VEX18 = os.path.join(DATA, "esa", "ORVV__110301000000_00357.BSP")
ET_20131229 = 441547200.0
ET_20110328 = 354542400.0


def si(v):
    return [float(x) * 1e3 for x in v]


def kepler():
    cases = []
    mu_mars = 4.282837362069909e4  # km^3/s^2 (gm_de440.tpc BODY499)
    # MEX-like ellipse, a near-circular low orbit, a retrograde high-eccentricity orbit, and a hyperbolic flyby
    for name, mu, s0 in (("MEX-like ellipse", mu_mars, [-7974.431, -4921.031, 3547.765, 0.01945, 1.01529, -1.63206]),
                         ("near-circular", 398600.435507, [7000.0, 0.0, 0.0, 0.0, 5.3, 5.3]),
                         ("retrograde e=0.9", 398600.435507, [8000.0, 100.0, -50.0, 0.3, -9.5, 0.4]),
                         ("hyperbolic flyby", 1.26686531900e8, [-2.0e6, 3.0e5, 1.0e5, 12.0, 1.5, -0.5])):
        rows = []
        for dt in [0.0, 1.0, -1.0, 600.0, -4000.0, 25000.0, 86400.0, -250000.0, 1.0e6] + [RNG.uniform(-5e5, 5e5) for _ in range(12)]:
            rows.append([dt] + si(sp.prop2b(mu, s0, dt)))
        cases.append(dict(name=name, mu=mu * 1e9, state0=si(s0), rows=rows))
    elements = []
    for a, e, inc, node, argp, m0, mu in ((8600.0, 0.57, 1.51, 0.3, 5.9, 0.7, mu_mars), (42164.0, 0.0003, 0.02, 4.0, 1.0, 6.0, 398600.435507),
                                          (24000.0, 0.73, 1.1, 2.2, 4.7, 3.0, 398600.435507)):
        rows = []
        for dt in (0.0, 1234.5, -80000.0, 3.0e5):
            # conics: elts = (rp, ecc, inc, lnode, argp, m0, t0, mu), angles in rad
            rows.append([dt] + si(sp.conics([a * (1 - e), e, inc, node, argp, m0, 0.0, mu], dt)))
        elements.append(dict(a=a * 1e3, e=e, i=inc, raan=node, argp=argp, mean_anomaly=m0, mu=mu * 1e9, rows=rows))
    return dict(states=cases, elements=elements, oracle="CSPICE prop2b / conics")


def fetch_horizons_table(path):
    """The committed 1-minute table: MEX wrt Mars centre, ICRF, geometric, TDB, km and km/s, CSV.
    (The 2-hourly tables horizons_mex_20131229.txt, horizons_vex_20110328.txt and horizons_earth_ssb.txt
    in tests/data were fetched the same way with COMMAND -41/-248/399, CENTER 500@499/500@299/500@0.)"""
    q = {"format": "text", "COMMAND": "'-41'", "OBJ_DATA": "'NO'", "MAKE_EPHEM": "'YES'", "EPHEM_TYPE": "'VECTORS'",
         "CENTER": "'500@499'", "REF_PLANE": "'FRAME'", "START_TIME": "'2013-12-29 00:50'",
         "STOP_TIME": "'2013-12-29 01:55'", "STEP_SIZE": "'1 m'", "VEC_TABLE": "'2'", "CSV_FORMAT": "'YES'",
         "OUT_UNITS": "'KM-S'", "VEC_CORR": "'NONE'", "TIME_TYPE": "'TDB'"}
    args = [a for k, v in q.items() for a in ("--data-urlencode", f"{k}={v}")]
    text = subprocess.run(["curl", "-fsSG", "--max-time", "120", "https://ssd.jpl.nasa.gov/api/horizons.api"] + args,
                          capture_output=True, check=True).stdout
    assert b"$$SOE" in text, text[:500]
    with open(path, "wb") as f:  # without the footer line that carries a contact address
        f.writelines(line for line in text.splitlines(True) if not line.lstrip().startswith(b"Inquiries"))


def horizons_truth():
    table = os.path.join(TESTS, "data", "horizons_mex_20131229_1min.txt")
    if not os.path.exists(table):
        fetch_horizons_table(table)
    sp.kclear()
    sp.furnsh(MEX)
    a, b = ET_20131229 + 50 * 60, ET_20131229 + 115 * 60   # the table spans 00:50 .. 01:55 TDB
    ticks = sorted({int(a * TICKS), int(b * TICKS)} | {RNG.randint(int(a * TICKS), int(b * TICKS)) for _ in range(60)}
                   | {int((a + 60 * k) * TICKS) for k in (0, 7, 33)})
    rows = [[t] + si(sp.spkgeo(-41, t / TICKS, "J2000", 499)[0]) for t in ticks]
    sp.kclear()
    return dict(table="horizons_mex_20131229_1min.txt", truth="CSPICE spkgeo on ORMM_T19_131201000000_01033.BSP", samples=rows)


def utc_to_et(y, mo, d, h, mi, s):
    """TDB seconds past J2000 of a UTC calendar epoch, via ERFA (geocentric TDB-TT, Fairhead-Bretagnon)."""
    u1, u2 = erfa.dtf2d("UTC", y, mo, d, h, mi, s)
    t1, t2 = erfa.taitt(*erfa.utctai(u1, u2))
    tt = (t1 - 2451545.0) * 86400.0 + t2 * 86400.0
    return tt + erfa.dtdb(t1, t2, 0.0, 0.0, 0.0, 0.0)


def oem():
    sp.kclear()
    sp.furnsh(VEX)

    def line(label, et):
        s = sp.spkgeo(-248, et, "J2000", 299)[0]
        return label + " " + " ".join(f"{v:.15E}" for v in s)

    head = ["CCSDS_OEM_VERS = 2.0", "CREATION_DATE = 2026-11-21T00:00:00", "ORIGINATOR = doppio tools/oracle/ephem_orbits.py", ""]

    def meta(system, start, stop, extra=()):
        return ["META_START", "OBJECT_NAME = VENUS EXPRESS", "OBJECT_ID = 2005-045A", "CENTER_NAME = VENUS",
                "REF_FRAME = EME2000", f"TIME_SYSTEM = {system}", f"START_TIME = {start}", f"STOP_TIME = {stop}",
                *extra, "META_STOP", ""]

    def hms(sec):
        return f"{sec // 3600:02d}:{sec % 3600 // 60:02d}:00"

    # file 1: TDB tags; two segments separated by a 5-minute gap (09:00..10:00 Hermite, 10:05..11:00 Lagrange)
    out = head + meta("TDB", "2011-03-28T09:00:00.000", "2011-03-28T10:00:00.000",
                      ("INTERPOLATION = HERMITE", "INTERPOLATION_DEGREE = 7"))
    out += ["COMMENT states from ORVV_T19_110301000000_00357.BSP (ESOC reconstructed orbit)"]
    out += [line(f"2011-03-28T{hms(sec)}.000", ET_20110328 + sec) for sec in range(9 * 3600, 10 * 3600 + 1, 300)]
    out += [""] + meta("TDB", "2011-03-28T10:05:00.000", "2011-03-28T11:00:00.000",
                       ("INTERPOLATION = LAGRANGE", "INTERPOLATION_DEGREE = 7"))
    out += [line(f"2011-03-28T{hms(sec)}.000", ET_20110328 + sec) for sec in range(10 * 3600 + 300, 11 * 3600 + 1, 300)]
    tdb_path = os.path.join(TESTS, "data", "vex_em081c_tdb.oem")
    with open(tdb_path, "w") as f:
        f.write("\n".join(out) + "\n")

    # file 2: UTC tags in day-of-year form, 11:30 .. 13:00 UTC, 180 s, usable span narrower than the nodes,
    # followed by a covariance block that a reader must skip
    out = head + meta("UTC", "2011-087T11:30:00", "2011-087T13:00:00",
                      ("USEABLE_START_TIME = 2011-087T11:39:00", "USEABLE_STOP_TIME = 2011-087T12:51:00"))
    utc_nodes = []
    for sec in range(11 * 3600 + 1800, 13 * 3600 + 1, 180):
        et = utc_to_et(2011, 3, 28, sec // 3600, sec % 3600 // 60, 0.0)
        utc_nodes.append(et)
        out.append(line(f"2011-087T{hms(sec)}Z", et))
    out += ["", "COVARIANCE_START", "EPOCH = 2011-087T11:30:00", "COV_REF_FRAME = EME2000"]
    out += [" ".join("1.0E-06" for _ in range(k + 1)) for k in range(6)] + ["COVARIANCE_STOP"]
    utc_path = os.path.join(TESTS, "data", "vex_em081c_utc.oem")
    with open(utc_path, "w") as f:
        f.write("\n".join(out) + "\n")

    # independent validity check of the files just written
    import oem as oemlib
    segs = list(oemlib.OrbitEphemerisMessage.open(tdb_path).segments)
    assert [len(list(x.states)) for x in segs] == [13, 12] and segs[0].metadata["TIME_SYSTEM"] == "TDB"
    assert abs(list(segs[0].states)[3].position[1] - sp.spkgeo(-248, ET_20110328 + 9 * 3600 + 900, "J2000", 299)[0][1]) < 1e-9
    segs = list(oemlib.OrbitEphemerisMessage.open(utc_path).segments)
    assert [len(list(x.states)) for x in segs] == [31] and segs[0].metadata["TIME_SYSTEM"] == "UTC"

    def truth(a, b, n):
        ticks = sorted({math.ceil(a * TICKS), math.floor(b * TICKS)} | {RNG.randint(math.ceil(a * TICKS), math.floor(b * TICKS)) for _ in range(n)})
        return [[t] + si(sp.spkgeo(-248, t / TICKS, "J2000", 299)[0]) for t in ticks]

    res = dict(tdb_file="vex_em081c_tdb.oem", utc_file="vex_em081c_utc.oem",
               truth="CSPICE spkgeo on ORVV_T19_110301000000_00357.BSP",
               tdb_hermite_segment=truth(ET_20110328 + 9 * 3600, ET_20110328 + 10 * 3600, 30),
               tdb_lagrange_segment=truth(ET_20110328 + 10 * 3600 + 300, ET_20110328 + 11 * 3600, 30),
               # usable span of the UTC segment: nodes 3 .. 27
               utc_segment=truth(utc_nodes[3], utc_nodes[27], 40),
               # in the gap between the two TDB segments; inside the UTC nodes but outside the usable span
               gap_ticks=int((ET_20110328 + 10 * 3600 + 120) * TICKS),
               unusable_ticks=int((utc_nodes[1] + 30) * TICKS),
               utc_node_et=[utc_nodes[0], utc_nodes[-1]])
    sp.kclear()
    return res


def esoc_nodes():
    """Raw ESOC nodes (one list per ESOC block = type-18 segment / type-19 mini-segment) and CSPICE truth
    between consecutive nodes."""
    out = []

    def case(name, center, target, arcs, margin):
        jitter = epoch_jitter([a[1] for a in arcs])
        arcs = [a[0] for a in arcs]
        truth = [row for nodes in arcs for row in between(nodes, target, center, margin)]
        steps = [b[0] - a[0] for nodes in arcs for a, b in zip(nodes, nodes[1:])]
        out.append(dict(name=name, center=center, arcs=arcs, truth=truth, steps=[min(steps), max(steps)],
                        epoch_jitter=jitter))
        print(f"  {name}: {len(arcs)} blocks, {sum(map(len, arcs))} nodes, steps {min(steps):.1f}..{max(steps):.1f} s, "
              f"{len(truth)} truth states; node epoch inconsistency rms {jitter['rms_s']:.2e} s, max {jitter['max_s']:.2e} s, "
              f"across-track {jitter['max_across_m']:.1e} m")

    def nodes_of(d, lo=None, hi=None):
        """(nodes as [et, state in m and m/s], raw packets as [et, 12 doubles in km])."""
        m = int(d[-1])
        ep = d[12 * m:13 * m]
        rng = range(m) if lo is None else range(max(lo, 0), min(hi, m))
        return [[ep[k]] + si(d[12 * k:12 * k + 6]) for k in rng], [[ep[k]] + d[12 * k:12 * k + 12] for k in rng]

    # VEX during EM081c (2011-03-28, 08:45-11:30 UTC): one smooth ESOC block (05:10..14:11 TDB, 245 nodes)
    sp.kclear()
    sp.furnsh(VEX18)
    vex = read_segments(VEX18)
    et0 = ET_20110328 + 10 * 3600
    d = [s for s in vex if s["t0"] <= et0 <= s["t1"]][-1]["data"]
    m = int(d[-1])
    ep = d[12 * m:13 * m]
    lo, hi = bisect.bisect_left(ep, ET_20110328 + 8 * 3600), bisect.bisect_right(ep, ET_20110328 + 12.5 * 3600)
    case("VEX during EM081c (2011-03-28T08:00..12:30 TDB)", 299, -248, [nodes_of(d, lo, hi)], 5)
    # the same evening (19:00..22:00 TDB) ESOC cut the orbit into short blocks (alternating ~80 s blocks of
    # 11 nodes and 10-35 min blocks of 11-27 nodes): every interval of every block is sampled, including the
    # block edges where interpolation windows are one-sided
    lo, hi = ET_20110328 + 19 * 3600, ET_20110328 + 22 * 3600
    case("VEX 2011-03-28T19:00..22:00 TDB, short ESOC blocks incl. block edges", 299, -248,
         [nodes_of(s["data"]) for s in vex if s["t0"] >= lo and s["t1"] <= hi], 0)
    # VEX pericentre passage of the same day (fastest dynamics): 60 nodes around the minimum radius
    best = None
    for s in vex:
        if s["t1"] < ET_20110328 or s["t0"] > ET_20110328 + 86400:
            continue
        dd = s["data"]
        for i in range(int(dd[-1])):
            r = math.sqrt(sum(x * x for x in dd[12 * i:12 * i + 3]))
            if best is None or r < best[0]:
                best = (r, dd, i)
    r, dd, i = best
    case(f"VEX pericentre 2011-03-28 (r = {r:.0f} km)", 299, -248, [nodes_of(dd, i - 30, i + 30)], 5)
    # MEX: 60 nodes around the 2013-12-29 01:23 TDB pericentre (GR035)
    seg = read_segments(MEX)[0]
    d = seg["data"]
    n = int(d[-1])
    tail = 2 + 2 * (n + 1) + n // 100
    ptr, bounds = d[len(d) - 2 - (n + 1):len(d) - 2], d[len(d) - tail:len(d) - tail + n + 1]
    k = bisect.bisect_right(bounds, ET_20131229 + 4980.0) - 1
    mini = d[int(ptr[k]) - 1:int(ptr[k + 1]) - 1]
    m = int(mini[-1])
    j = bisect.bisect_left(mini[12 * m:13 * m], ET_20131229 + 4980.0)
    sp.kclear()
    sp.furnsh(MEX)
    case("MEX pericentre 2013-12-29 (GR035)", 499, -41, [nodes_of(mini, j - 30, j + 30)], 5)
    sp.kclear()
    return out


def epoch_jitter(blocks):
    """Consistency of consecutive ESOC nodes: x(i+1) - x(i) against the integral of the velocity records
    (cubic Hermite quadrature on (vel, acc), exact to ~1e-10 m here). The mismatch is along the velocity;
    divided by the speed it is the difference of the epoch errors of the two nodes."""
    dts, across = [], 0.0
    for packets in blocks:
        p = np.array(packets)
        h = np.diff(p[:, 0])[:, None]
        x, v, a = p[:, 1:4], p[:, 7:10], p[:, 10:13]
        res = (x[1:] - x[:-1]) - (h / 2 * (v[:-1] + v[1:]) + h * h / 12 * (a[:-1] - a[1:]))
        vm = 0.5 * (v[:-1] + v[1:])
        speed = np.linalg.norm(vm, axis=1)
        along = np.einsum("ij,ij->i", res, vm) / speed
        if len(along):
            across = max(across, float(np.linalg.norm(res - along[:, None] * vm / speed[:, None], axis=1).max()) * 1e3)
        dts += list(along / speed)
    dts = np.array(dts)
    return dict(rms_s=float(np.sqrt(np.mean(dts ** 2))), max_s=float(np.abs(dts).max()), max_across_m=across)


def between(nodes, target, center, margin):
    """CSPICE states at one tick epoch inside each node interval, `margin` nodes away from either end."""
    ep = [r[0] for r in nodes]
    rows = []
    for i in range(margin, len(ep) - 1 - margin):
        t = int((ep[i] + 0.37 * (ep[i + 1] - ep[i])) * TICKS)
        if ep[i] < t / TICKS < ep[i + 1]:
            rows.append([t] + si(sp.spkgeo(target, t / TICKS, "J2000", center)[0]))
    return rows


def main():
    doc = {"generator": "tools/oracle/ephem_orbits.py", "units": "ticks of 1/1024 s TDB past J2000; m; m/s; rad",
           "ticks_per_second": TICKS, "kepler": kepler(), "horizons": horizons_truth(), "oem": oem(),
           "esoc_nodes": esoc_nodes()}
    path = os.path.join(TESTS, "fixtures", "orbits.json")
    with open(path, "w") as f:
        json.dump(doc, f, separators=(",", ":"))
    print(f"-> {path} ({os.path.getsize(path)} B)")


if __name__ == "__main__":
    main()
