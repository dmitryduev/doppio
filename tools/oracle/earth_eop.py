#!/usr/bin/env python3
"""Oracle for the EOP series of doppio-earth: independent parsing of the real-data excerpts
(astropy readers for 20 C04 and finals2000A, a minimal reader for the 14 C04 layout),
an independent implementation of the IERS interpolation recipe, astropy's own leap-second-aware
UT1-UTC interpolation as a sanity bound, and end-to-end ITRS->GCRS matrices built with pyerfa.
Output: crates/doppio-earth/tests/fixtures/eop.json

Run after earth_data.py: .venv/bin/python -I tools/oracle/earth_eop.py
"""
import json
import sys
import warnings
from pathlib import Path

import erfa
import numpy as np
from astropy.io import ascii
from astropy.time import Time
from astropy.utils import iers

sys.path.insert(0, str(Path(__file__).resolve().parent))
import earth_models as em  # noqa: E402

warnings.simplefilter("ignore")
DATA = em.ROOT / "crates/doppio-earth/tests/data/eop"
rng = np.random.default_rng(42)
MAS = em.AS2R * 1e-3


def si(mjd, x, y, ut1_utc, lod, dx, dy):
    """One record in the units doppio-earth stores (rad, s; UT1-TAI); None = not tabulated."""
    f = lambda v, k: None if v is None else float(v) * k  # noqa: E731
    return dict(mjd=int(mjd), xp=f(x, 1), yp=f(y, 1), ut1_tai=float(ut1_utc) - em.tai_minus_utc(mjd), lod=f(lod, 1), dx=f(dx, 1), dy=f(dy, 1))


def val(r, col):
    """Plain float of a table cell in the units of the file; None if masked (blank in the file)."""
    v = r[col]
    return None if np.ma.is_masked(v) else float(getattr(v, "value", v))


def sample(rows):
    idx = sorted(set([0, 1, len(rows) - 2, len(rows) - 1] + list(rng.integers(0, len(rows), 12))))
    return dict(n=len(rows), first=rows[0]["mjd"], last=rows[-1]["mjd"], rows=[rows[i] for i in idx])


files = {}
# --- 20 C04: astropy IERS_B reader -----------------------------------------------------------------
for name in ("eopc04_20.2016-2017.txt", "eopc04_20.tail.txt"):
    b = iers.IERS_B.read(str(DATA / name))
    v = lambda r, c, k=1.0: val(r, c) * k  # noqa: E731
    rows = [
        si(v(r, "MJD"), v(r, "PM_x", em.AS2R), v(r, "PM_y", em.AS2R), v(r, "UT1_UTC"), v(r, "LOD"), v(r, "dX_2000A", em.AS2R), v(r, "dY_2000A", em.AS2R))
        for r in b
    ]
    files[name] = sample(rows)

# --- finals2000A: astropy CDS reader (Bulletin A columns) ---------------------------------------
for name in ("finals2000A.head.all", "finals2000A.2016-2017.all", "finals2000A.tail.all"):
    # the CDS fixed-column reader underneath astropy's IERS_A (which itself insists on predictions)
    a = ascii.read(str(DATA / name), format="cds", readme=iers.IERS_A_README)
    rows = []
    for r in a:
        if np.ma.is_masked(r["PM_x_A"]):
            continue  # date-only records at the end of the file
        m = lambda c: val(r, c)  # noqa: E731
        s = lambda v, k: None if v is None else v * k  # noqa: E731
        row = si(m("MJD"), m("PM_x_A") * em.AS2R, m("PM_y_A") * em.AS2R, m("UT1_UTC_A"), s(m("LOD_A"), 1e-3), s(m("dX_2000A_A"), MAS), s(m("dY_2000A_A"), MAS))
        flags = [str(r[c]) for c in ("PolPMFlag_A", "UT1Flag_A", "NutFlag_A")]
        row["kind"] = "Predicted" if "P" in flags else "Rapid"
        rows.append(row)
    files[name] = sample(rows)
    files[name]["n_predicted"] = sum(r["kind"] == "Predicted" for r in rows)
    files[name]["n_no_pole_offsets"] = sum(r["dx"] is None for r in rows)

# --- 14 C04 layout (pypride's eopc04.cat): minimal independent reader ------------------------------
c04 = {}
for name in ("eopc04_14.2011-03.cat", "eopc04_14.2013-12.cat", "eopc04_14.tail.cat", "eopc04_20.2016-2017.txt"):
    c04[name] = em.read_c04(DATA / name)
for name in ("eopc04_14.2011-03.cat", "eopc04_14.2013-12.cat", "eopc04_14.tail.cat"):
    raw = c04[name]
    rows = [si(m, r["xp"], r["yp"], r["ut1_utc"], r["lod"], r["dx"], r["dy"]) for m, r in sorted(raw.items())]
    files[name] = sample(rows)
    files[name]["n_predicted"] = sum(r["ex"] >= 0.999 for r in raw.values())
    files[name]["n_rapid"] = sum(r["ex"] < 0.999 and r["dx"] == 0.0 and r["dy"] == 0.0 for r in raw.values())


# --- interpolation ----------------------------------------------------------------------------------
def epochs(rows, n, extra=()):
    mjds = sorted(rows)
    out = [(mjds[0], 0.0), (mjds[0], 40000.0), (mjds[-2], 80000.0), (mjds[-1], 0.0)] + list(extra)
    for _ in range(n):
        out.append((int(rng.integers(mjds[0], mjds[-1])), float(rng.uniform(0.0, em.DAY))))
    return out


interp = {}
# around the leap second of 2016-12-31 (MJD 57753), including two epochs inside the leap second itself
leap = [(57753, s) for s in (21600.0, 43200.0, 64800.0, 86399.0, 86400.25, 86400.75)] + [(57752, 43200.0), (57754, 0.0), (57754, 43200.0)]
b = iers.IERS_B.read(str(DATA / "eopc04_20.2016-2017.txt"))
for name, extra in (("eopc04_20.2016-2017.txt", leap), ("eopc04_14.tail.cat", leap[:6]), ("eopc04_14.2013-12.cat", ())):
    rows = {m: r for m, r in c04[name].items()}
    if name == "eopc04_14.tail.cat":
        rows = {m: r for m, r in rows.items() if m <= 57800}  # keep clear of the dX = dY = 0 tail
    cases = []
    for day, sec in epochs(rows, 30, extra):
        e = em.eop_at(rows, day, sec)
        leg = em.eop_at(rows, day, sec, legacy=True)
        case = dict(utc=(day, sec), legacy_ut1_tai=leg["ut1_tai"], **e)
        if name.startswith("eopc04_20") and sec < em.DAY and day < max(rows):
            # astropy: linear interpolation of UT1-UTC with the leap-second jump taken out
            t = Time(2400000.5 + day, sec / em.DAY, format="jd", scale="utc")
            case["astropy_ut1_tai"] = float(b.ut1_utc(t).to_value("s")) - em.tai_minus_utc(day)
        cases.append(case)
    interp[name] = dict(last=max(rows), cases=cases)


# --- end to end: TT -> ITRS->GCRS matrix -----------------------------------------------------------
def chain(rows, tt, legacy):
    utc = em.tt_to_utc(tt)
    e = em.eop_at(rows, utc[0], utc[1], legacy=legacy)
    tai = em.norm(tt[0], tt[1] - 32.184)
    ut1 = em.norm(tai[0], tai[1] + e["ut1_tai"])
    lib = em.libration(tt, ut1)
    if legacy:  # pypride: IAU 2000A, IERS 2010 ocean tides, polar-motion libration only
        ut1_mjd = ut1[0] + ut1[1] / em.DAY
        oc = em.ortho(ut1_mjd)
        xys = erfa.xys00a(2400000.5 + tt[0], tt[1] / em.DAY)
        dut1 = oc[2]
    else:
        oc = em.hf_eval(em.DESAI, tt, ut1)
        xys = erfa.xys06a(2400000.5 + tt[0], tt[1] / em.DAY)
        dut1 = oc[2] + lib[2]
    xp, yp = e["xp"] + oc[0] + lib[0], e["yp"] + oc[1] + lib[1]
    ut1 = em.norm(ut1[0], ut1[1] + dut1)
    m = em.c2t(xys, tt, ut1, xp, yp, e["dx"], e["dy"]).T
    return dict(tt=tt, ut1=ut1, xp=xp, yp=yp, m=m.ravel().tolist())


chains = {}
for name, legacy in (("eopc04_20.2016-2017.txt", False), ("eopc04_14.2013-12.cat", True), ("eopc04_14.2013-12.cat", False)):
    rows = c04[name]
    mjds = sorted(rows)
    cases = []
    for _ in range(12):
        utc = (int(rng.integers(mjds[0] + 1, mjds[-1] - 1)), float(rng.uniform(0.0, em.DAY)))
        cases.append(chain(rows, em.utc_to_tt(utc), legacy))
    if not legacy and name.startswith("eopc04_20"):
        cases.append(chain(rows, em.norm(57753, 86400.5 + 36.0 + 32.184), legacy))  # inside the leap second
    chains[f"{name}:{'legacy' if legacy else 'default'}"] = cases

out = em.ROOT / "crates/doppio-earth/tests/fixtures/eop.json"
out.write_text(json.dumps(dict(files=files, interp=interp, chains=chains)))
print(out, out.stat().st_size, "bytes")
