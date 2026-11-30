"""Shared helpers for the doppio-station oracle/data scripts: independent Python readers of the
raw catalogue files under .notes/downloads and the ITRF2020 position model
X(t) = X0 + V (t - t0) + PSD(t).  Uses numpy + pyerfa only."""
import math
import re
from pathlib import Path

import erfa
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
DL = ROOT / ".notes/downloads"
LEGACY = ROOT / ".reference/pypride/src/pypride/cats"
CRATE = ROOT / "crates/doppio-station"
YEAR_D = 365.25


def mjd_ymd(y, m, d):
    """MJD of a Gregorian date (via ERFA)."""
    a, b = erfa.cal2jd(y, m, d)
    return a + b - 2400000.5


def mjd_sinex(s):
    """SINEX epoch YY:DDD:SSSSS -> MJD (None for the open-ended 00:000:00000)."""
    yy, ddd, sss = (int(x) for x in s.split(":"))
    if yy == 0 and ddd == 0 and sss == 0:
        return None
    year = 1900 + yy if yy >= 50 else 2000 + yy
    return mjd_ymd(year, 1, 1) + ddd - 1 + sss / 86400.0


def read_ns_codes(path=DL / "ivs/ns-codes.txt"):
    """-> list of (code, name, domes, cdp, description)."""
    rows = []
    for l in open(path, encoding="latin-1"):
        if l.startswith("*") or not l.strip():
            continue
        f = l.split(None, 4)
        rows.append((f[0], f[1], f[2], f[3], f[4].strip() if len(f) > 4 else ""))
    return rows


def read_ssc(path):
    """ITRF SSC text -> (frame, epoch_year, [dict(domes, site, cdp, solns=[dict(pos, vel, start, end)])])."""
    lines = open(path).read().splitlines()
    title = next(l for l in lines if "EPOCH" in l)
    frame = title.split()[0]
    epoch = float(re.search(r"EPOCH\s+([0-9.]+)", title).group(1))
    out, by_key, i = [], {}, 0
    while i < len(lines):
        l = lines[i]
        if len(l) > 36 and l[26:30] == "VLBI":
            f = l[30:].split()
            v = lines[i + 1][9:].split()
            soln = dict(
                pos=np.array([float(x) for x in f[1:4]]),
                vel=np.array([float(x) for x in v[0:3]]),  # m/yr
                start=mjd_sinex(f[8]) if len(f) > 8 else None,
                end=mjd_sinex(f[9]) if len(f) > 9 else None,
            )
            key = (l[:9], f[0])
            if key not in by_key:
                by_key[key] = dict(domes=l[:9], site=l[10:26].strip(), cdp=f[0], solns=[])
                out.append(by_key[key])
            by_key[key]["solns"].append(soln)
            i += 2
        else:
            i += 1
    return frame, epoch, out


def read_psd(path):
    """ITRF PSD .dat -> {cdp: [dict(mjd, enu={'E': [(kind, amp_m, tau_yr)], ...})]}."""
    out = {}
    cur = None
    for l in open(path):
        f = l.split()
        if not f:
            continue
        if f[0] not in "ENU":
            cur = dict(mjd=mjd_sinex(f[3]), enu={})
            out.setdefault(f[0], []).append(cur)
            f = f[4:]
        comp, model = f[0], int(f[1])
        p = []
        for x in f[2:]:
            try:
                p.append(float(x))
            except ValueError:
                break
        kinds = {0: "", 1: "L", 2: "E", 3: "LE", 4: "EE", 5: "LL"}[model]
        cur["enu"][comp] = [(k, p[2 * j] * 1e-3, p[2 * j + 1]) for j, k in enumerate(kinds)]
    return out


def enu_matrix(xyz):
    """Rows E, N, U at the GRS80 geodetic position of xyz (ERFA gc2gd, ellipsoid 2 = GRS80)."""
    lon, lat, _ = erfa.gc2gd(2, xyz)
    sl, cl, sp, cp = math.sin(lon), math.cos(lon), math.sin(lat), math.cos(lat)
    return np.array([[-sl, cl, 0.0], [-sp * cl, -sp * sl, cp], [cp * cl, cp * sl, sp]])


def psd_xyz(events, xyz, mjd):
    """Post-seismic deformation [m] in ITRF at MJD (IGN parametric models, summed over quakes)."""
    enu = np.zeros(3)
    for ev in events:
        if mjd <= ev["mjd"]:
            continue
        dt = (mjd - ev["mjd"]) / YEAR_D
        for k, comp in enumerate("ENU"):
            for kind, amp, tau in ev["enu"].get(comp, []):
                enu[k] += amp * (math.log(1 + dt / tau) if kind == "L" else 1 - math.exp(-dt / tau))
    return enu_matrix(xyz).T @ enu


def pick_soln(solns, mjd):
    """The SOLN whose [start, end) interval contains mjd; None in a gap or outside the data span
    (there the ITRF has no position: earthquakes, decommissioned antennas)."""
    for s in solns:
        if (s["start"] is None or mjd >= s["start"]) and (s["end"] is None or mjd < s["end"]):
            return s
    return None


def itrf_position(entry, epoch_year, psd, mjd):
    """ITRF position [m] at MJD of one SSC entry: linear motion of the valid SOLN + PSD (None when
    no solution is valid at that epoch)."""
    s = pick_soln(entry["solns"], mjd)
    if s is None:
        return None
    t0 = mjd_ymd(int(epoch_year), 1, 1)
    x = s["pos"] + s["vel"] * (mjd - t0) / YEAR_D
    return x + psd_xyz(psd.get(entry["cdp"], []), x, mjd)


def itrf_names(entries, ns):
    """Map SSC entries to IVS names: by CDP number, else by DOMES, else the upper-cased site name.
    -> {canonical name: (entry, [alias names])}; the canonical name is the first ns-codes match."""
    out = {}
    for e in entries:
        names = [n for (_, n, _, cdp, _) in ns if cdp == e["cdp"] and n != "--------"]
        if not names:
            names = [n for (_, n, dom, _, _) in ns if dom == e["domes"] and n != "--------"]
        if not names:
            names = [e["site"].upper().replace(" ", "_")[:8]]
        names = list(dict.fromkeys(names))
        out[names[0]] = (e, names[1:])
    return out


def read_rfc(sta=DL / "rfc/rfc_2026c.sta", vel=DL / "rfc/rfc_2026c.vel"):
    """-> {name: (pos_m at 2000.0, vel_m_per_yr)}."""
    def grab(path, tag):
        out = {}
        for l in open(path):
            if l.startswith(tag):
                f = l.split()
                out[f[1]] = np.array([float(f[f.index(k) + 1]) for k in ("X:", "Y:", "Z:")]) * 1e-3
        return out
    p, v = grab(sta, "STA_GCX:"), grab(vel, "STA_GVX:")
    return {n: (p[n], v[n]) for n in p if n in v}
