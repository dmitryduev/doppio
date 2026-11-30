"""Shared helpers for the doppio-validate oracle generators: an independent (Python + netCDF4)
reading of a vgosDB session directory. Deliberately does not mirror the Rust code structure.

Run generators with: .venv/bin/python -I tools/oracle/validate_<name>.py
"""
import glob
import os
import re

import netCDF4
import numpy as np

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
CRATE = os.path.join(REPO, "crates", "doppio-validate")
FIXTURES = os.path.join(CRATE, "tests", "fixtures")
TEST_DATA = os.path.join(CRATE, "tests", "data")
DOWNLOADS = os.environ.get("DOPPIO_VALIDATION_DATA", os.path.join(REPO, ".notes", "downloads"))

C = 299792458.0


def session_dirs():
    """Unpacked vgosDB sessions under DOPPIO_VALIDATION_DATA/vgosdb/<name>_x/<name>/."""
    return sorted(d.rstrip("/") for d in glob.glob(os.path.join(DOWNLOADS, "vgosdb", "*_x", "*", "")))


def newest_wrapper(session_dir):
    def key(p):
        m = re.search(r"_V(\d+)_i([A-Za-z0-9]+)_k([A-Za-z0-9]+)\.wrp$", p)
        return (int(m.group(1)), m.group(3) == "all", m.group(2) == "IVS", os.path.basename(p))

    return max(glob.glob(os.path.join(session_dir, "*.wrp")), key=key)


def wrapper_files(wrapper):
    """[(station or None, default_dir, file name)] for every .nc file a wrapper references."""
    out, ddir, depth, station = [], "", 0, None
    for line in open(wrapper, encoding="latin-1"):
        t = line.split()
        if not t or t[0].startswith("!"):
            continue
        k = t[0].lower()
        if k == "begin":
            depth += 1
            if len(t) > 2 and t[1].lower() == "station":
                station = t[2]
        elif k == "end":
            depth -= 1
            if depth == 0:
                ddir, station = "", None
        elif k == "default_dir":
            ddir = t[1]
        elif t[0].endswith(".nc"):
            out.append((station, ddir, t[0]))
    return out


class Session:
    def __init__(self, session_dir, wrapper=None):
        self.dir = session_dir
        self.wrapper = wrapper or newest_wrapper(session_dir)
        self.files = wrapper_files(self.wrapper)

    def path(self, where, stem, band=None, station=False):
        """File whose name starts with `stem` (+ optional _b<band>), preferring one without a _k tag."""
        hits = []
        for sta, ddir, name in self.files:
            if (sta if station else ddir) != where or (station and sta is None) or (not station and sta is not None):
                continue
            parts = name[:-3].split("_")
            if parts[0] != stem:
                continue
            b = [p[1:] for p in parts[1:] if p.startswith("b")]
            if (band is None) != (not b) or (band is not None and b != [band]):
                continue
            kind = [p[1:] for p in parts[1:] if p.startswith("k")]
            hits.append((bool(kind), kind[0] if kind else "", os.path.join(self.dir, ddir, name)))
        if not hits:
            return None, None
        hits.sort()
        return hits[0][2], hits[0][1]

    def var(self, where, stem, name, band=None, station=False, rows=None):
        """Variable values with REPEAT expanded to `rows` leading entries; None if the file is absent."""
        p, _ = self.path(where, stem, band, station)
        if p is None:
            return None
        ds = netCDF4.Dataset(p)
        ds.set_auto_maskandscale(False)
        v = ds.variables[name]
        d = np.array(v[:])
        if "REPEAT" in v.ncattrs():
            d = np.broadcast_to(d, (int(v.getncattr("REPEAT")),) + d.shape).copy()
            if d.ndim > 1 and d.shape[-1] == 1 and v.dtype.kind != "S":
                d = d.reshape(d.shape[:-1])
        if rows is not None:
            assert d.shape[0] == rows, (p, name, d.shape, rows)
        return d

    def text(self, where, stem, name, **kw):
        d = self.var(where, stem, name, **kw)
        if d.ndim == 1:
            return d.tobytes().decode("latin-1").rstrip(" \0")
        return [bytes(r).decode("latin-1").rstrip(" \0") for r in d.reshape(-1, d.shape[-1])]


def stage_a(s):
    """IERS-2010 consensus delay from the quantities stored in the vgosDB: eq. 11.9 vacuum part,
    eq. 11.10 site-1 atmosphere term (stored NMF dry+wet slant delay), plus Calc's own bending,
    solid-tide, pole-tide and axis-offset contributions. Returns a dict of per-observation arrays."""
    gms = 1.3271244004127942e20  # DE440, as doppio_core::constants::GM_SUN
    nobs = int(s.var("", "Head", "NumObs")[0])
    stn = s.text("Apriori", "Station", "AprioriStationList")
    xyz = s.var("Apriori", "Station", "AprioriStationXYZ")
    src = s.text("Apriori", "Source", "AprioriSourceList")
    radec = s.var("Apriori", "Source", "AprioriSource2000RaDec")
    o2s = s.var("CrossReference", "ObsCrossRef", "Obs2Scan") - 1
    bl = np.array(s.text("Observables", "Baseline", "Baseline", rows=nobs)).reshape(nobs, 2)
    osrc = s.text("Observables", "Source", "Source")
    rot = s.var("Scan", "Rot-CF2J2K", "Rot-CF2J2K")
    earth = s.var("Scan", "Ephemeris", "EarthXYZ")
    sun = s.var("Scan", "Ephemeris", "SunXYZ")
    theo = s.var("ObsTheoretical", "DelayTheoretical", "DelayTheoretical")
    bend = s.var("ObsCalTheo", "Cal-Bend", "Cal-Bend", rows=nobs)[:, 0]
    etide = s.var("ObsCalTheo", "Cal-EarthTide", "Cal-EarthTide", rows=nobs)[:, 0]
    ptide = s.var("ObsCalTheo", "Cal-PoleTide", "Cal-PoleTide", rows=nobs)[:, 0]
    xs = s.text("CrossReference", "StationCrossRef", "CrossRefStationList")
    s2s = s.var("CrossReference", "StationCrossRef", "Scan2Station")
    axo, dry, wet = {}, {}, {}
    for name in stn:
        axo[name] = s.var(name, "Cal-AxisOffset", "Cal-AxisOffset", station=True)[:, 0]
        dry[name] = s.var(name, "Cal-SlantPathTropDry", "Cal-SlantPathTropDry", station=True)[:, 0]
        wet[name] = s.var(name, "Cal-SlantPathTropWet", "Cal-SlantPathTropWet", station=True)[:, 0]
    signs = {float(np.sign(v)) for d in dry.values() for v in d}
    assert len(signs) == 1, signs
    sign = signs.pop()  # +1: stored station terms are physical (vgosDbCalc); -1: negated (db2vgosDB)
    geom, axis, atm1 = np.zeros(nobs), np.zeros(nobs), np.zeros(nobs)
    for i in range(nobs):
        sc = o2s[i]
        n1, n2 = bl[i]
        m, dm = rot[sc, 0].T, rot[sc, 1].T  # stored blocks are the transpose of TRF->CRF
        x1, x2 = m @ xyz[stn.index(n1)], m @ xyz[stn.index(n2)]
        w1, w2 = dm @ xyz[stn.index(n1)], dm @ xyz[stn.index(n2)]
        ra, de = radec[src.index(osrc[i])]
        k = np.array([np.cos(de) * np.cos(ra), np.cos(de) * np.sin(ra), np.sin(de)])
        v = earth[sc, 1]
        u = gms / np.linalg.norm(sun[sc, 0])
        b = x2 - x1
        num = -(k @ b) / C * (1 - 2 * u / C**2 - (v @ v) / (2 * C**2) - (v @ w2) / C**2) - (v @ b) / C**2 * (1 + (k @ v) / (2 * C))
        geom[i] = num / (1 + k @ (v + w2) / C)
        r1, r2 = s2s[sc, xs.index(n1)] - 1, s2s[sc, xs.index(n2)] - 1
        axis[i] = sign * (axo[n2][r2] - axo[n1][r1])
        atm1[i] = sign * (dry[n1][r1] + wet[n1][r1]) * (k @ (w2 - w1)) / C
    model = geom + atm1 + bend + etide + ptide + axis
    return dict(nobs=nobs, theo=theo, geom=geom, atm1=atm1, bend=bend, etide=etide, ptide=ptide, axis=axis, model=model, sign=sign)
