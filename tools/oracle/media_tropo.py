#!/usr/bin/env python3
"""Oracle for the troposphere models of doppio-media -> crates/doppio-media/tests/fixtures/tropo.json

    .venv/bin/python -I tools/oracle/media_tropo.py <tuwien_dir>

<tuwien_dir> must hold vmf3.m and gpt3_5.grd (https://vmf.geo.tuwien.ac.at/codes/). Other inputs are
read from the repo: .notes/downloads/iers_testcases.json and, in crates/doppio-media/tests/data/,
2013362.v3gr_r and vlbi.ell (https://vmf.geo.tuwien.ac.at/station_coord_files/vlbi.ell).

What each block of the fixture is, and how independent it is of the Rust code:

* "iers": the published test cases of the IERS Conventions (2010) software (GMF, GPT, VMF1, VMF1_HT,
  APG, GPT2), copied verbatim from iers_testcases.json. Fully independent.
* "documented": the worked examples printed in the headers of TU Wien saasthyd.f / asknewet.f, and
  the VMF1 table of .notes/legacy-propagation.md sect. 6 (computed by another agent from the formulas).
* "vmf3": VMF3 / VMF3 with height correction at random points from an implementation written here
  from the MATLAB reference vmf3.m: coefficient tables parsed from vmf3.m (the Rust tables come from
  vmf3.f90), associated Legendre functions from scipy.special.lpmv instead of the V/W recurrences,
  day of year from datetime. The TU Wien sources document NO numerical test case for VMF3 or GPT3.
* "gpt3": GPT3 at random points, a line-by-line transliteration of gpt3_5_fast.m ("nearest node plus
  sign" stencil), reading the same gpt3_5.grd as the Rust test.
* "slant": zenith-to-slant chain on the real V3GR site file of 2013-12-28: numpy.interp in time, the
  VMF3 implementation above, Chen & Herring gradient mapping.
* "gpt3_chain": the empirical fallback end to end: GPT3 above -> Saastamoinen (saasthyd.f) and
  Askne-Nordius (asknewet.f) zenith delays -> VMF3 with height correction -> gradients.
"""
import datetime
import json
import math
import re
import sys
from pathlib import Path

import numpy as np
from scipy.special import lpmv

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "crates/doppio-media/tests/fixtures/tropo.json"
C = 299792458.0


def doy_of(mjd: float) -> float:
    d = datetime.date(1858, 11, 17) + datetime.timedelta(days=math.floor(mjd))
    return d.timetuple().tm_yday + (mjd - math.floor(mjd))


# ---------------------------------------------------------------------------------------- VMF3
def matlab_matrix(text: str, name: str) -> np.ndarray:
    m = re.search(rf"^{name} = \[(.*?)\];", text, re.S | re.M)
    return np.array([[float(x) for x in row.split()] for row in m.group(1).split(";")])


def vmf3(tab, ah, aw, mjd, lat, lon, zd, h_ell=None):
    el = math.pi / 2 - zd
    z = math.sin(lat)
    doy = doy_of(mjd)
    amp = {k: np.zeros(5) for k in ("bh", "bw", "ch", "cw")}
    i = 0
    for n in range(13):
        for m in range(n + 1):
            p = (-1) ** m * lpmv(m, n, z)  # unnormalised, without the Condon-Shortley phase
            v, w = p * math.cos(m * lon), p * math.sin(m * lon)
            for k in amp:
                amp[k] += tab["anm_" + k][i] * v + tab["bnm_" + k][i] * w
            i += 1
    c1, s1 = math.cos(doy / 365.25 * 2 * math.pi), math.sin(doy / 365.25 * 2 * math.pi)
    c2, s2 = math.cos(doy / 365.25 * 4 * math.pi), math.sin(doy / 365.25 * 4 * math.pi)
    bh, bw, ch, cw = (a[0] + a[1] * c1 + a[2] * s1 + a[3] * c2 + a[4] * s2 for a in (amp["bh"], amp["bw"], amp["ch"], amp["cw"]))
    s = math.sin(el)

    def frac(a, b, c):
        return (1 + a / (1 + b / (1 + c))) / (s + a / (s + b / (s + c)))

    mfh, mfw = frac(ah, bh, ch), frac(aw, bw, cw)
    if h_ell is not None:  # Niell (1996) height correction, vmf3_ht
        mfh += (1 / s - frac(2.53e-5, 5.49e-3, 1.14e-3)) * h_ell / 1000
    return mfh, mfw


# ---------------------------------------------------------------------------------------- GPT3
def gpt3(grid, mjd, lat, lon, h_ell):
    """Transliteration of gpt3_5_fast.m (it = 0). Returns the MATLAB outputs in MATLAB units."""
    doy = doy_of(mjd)
    gm, dMtr, Rg = 9.80665, 28.965e-3, 8.3143
    cosfy, coshy = math.cos(doy / 365.25 * 2 * math.pi), math.cos(doy / 365.25 * 4 * math.pi)
    sinfy, sinhy = math.sin(doy / 365.25 * 2 * math.pi), math.sin(doy / 365.25 * 4 * math.pi)

    def col(first, scale=1.0):  # seasonal value of the 5-column block starting at MATLAB column `first`
        c = grid[:, first - 1 : first + 4] * scale
        return c[:, 0] + c[:, 1] * cosfy + c[:, 2] * sinfy + c[:, 3] * coshy + c[:, 4] * sinhy

    T0g, p0g, Qg, dTg = col(8), col(3), col(13, 1e-3), col(18, 1e-3)
    ug, Hsg = grid[:, 22], grid[:, 23]
    ahg, awg, lag, Tmg = col(25, 1e-3), col(30, 1e-3), col(35), col(40)
    Gnh, Geh, Gnw, Gew = col(45, 1e-5), col(50, 1e-5), col(55, 1e-5), col(60, 1e-5)

    plon = (lon + 2 * math.pi) * 180 / math.pi if lon < 0 else lon * 180 / math.pi
    ppod = (-lat + math.pi / 2) * 180 / math.pi
    ipod = math.floor((ppod + 5) / 5)
    ilon = math.floor((plon + 5) / 5)
    diffpod = (ppod - (ipod * 5 - 2.5)) / 5
    difflon = (plon - (ilon * 5 - 2.5)) / 5
    if ipod == 37:
        ipod = 36
    if ilon == 73:
        ilon = 1
    if ilon == 0:
        ilon = 72
    indx = [(ipod - 1) * 72 + ilon]
    bilinear = 2.5 < ppod < 177.5
    if bilinear:
        sgn = lambda x: 1 if x >= 0 else -1  # Fortran sign(1, x); a zero difference carries zero weight
        ipod1 = ipod + sgn(diffpod)
        ilon1 = ilon + sgn(difflon)
        if ilon1 == 73:
            ilon1 = 1
        if ilon1 == 0:
            ilon1 = 72
        indx += [(ipod1 - 1) * 72 + ilon, (ipod - 1) * 72 + ilon1, (ipod1 - 1) * 72 + ilon1]
    ix = np.array(indx) - 1
    undul = ug[ix]
    redh = h_ell - undul - Hsg[ix]
    Tl = T0g[ix] + dTg[ix] * redh - 273.15
    c = gm * dMtr / (Rg * T0g[ix] * (1 + 0.6077 * Qg[ix]))
    pl = p0g[ix] * np.exp(-c * redh) / 100
    e0 = Qg[ix] * p0g[ix] / (0.622 + 0.378 * Qg[ix]) / 100
    el = e0 * (100 * pl / p0g[ix]) ** (lag[ix] + 1)
    if bilinear:
        dnpod1, dnlon1 = abs(diffpod), abs(difflon)
        dnpod2, dnlon2 = 1 - dnpod1, 1 - dnlon1

        def bil(v):
            return dnlon2 * (dnpod2 * v[0] + dnpod1 * v[1]) + dnlon1 * (dnpod2 * v[2] + dnpod1 * v[3])
    else:

        def bil(v):
            return v[0]

    return {
        "p_hPa": bil(pl), "T_C": bil(Tl), "dT_K_per_km": bil(dTg[ix]) * 1000, "Tm_K": bil(Tmg[ix]), "e_hPa": bil(el),
        "ah": bil(ahg[ix]), "aw": bil(awg[ix]), "la": bil(lag[ix]), "undu_m": bil(undul),
        "Gn_h_m": bil(Gnh[ix]), "Ge_h_m": bil(Geh[ix]), "Gn_w_m": bil(Gnw[ix]), "Ge_w_m": bil(Gew[ix]),
    }  # fmt: skip


def main() -> None:
    tuwien = Path(sys.argv[1])
    rng = np.random.default_rng(20261121)
    iers = json.loads((ROOT / ".notes/downloads/iers_testcases.json").read_text())
    out = {
        "_meta": {
            "generator": "tools/oracle/media_tropo.py",
            "units": "as in the reference routines (hPa, deg C, K/km, m); angles in rad; delays in m",
        },
        "iers": {k: iers[k]["cases"] for k in ("GMF", "GPT", "VMF1", "VMF1_HT", "APG", "GPT2")},
        "documented": {
            "saasthyd": {"p_hPa": 1000.0, "lat_deg": 48.0, "h_m": 200.0, "zhd_m": 2.2763},
            "asknewet": {"e_hPa": 10.9621, "Tm_K": 273.8720, "lambda": 2.8071, "zwd_m": 0.1176},
            # .notes/legacy-propagation.md sect. 6: ALGOPARK record of 2013362.vmf1_r, lat +45.9555 deg
            "vmf1_notes": {
                "ah": 0.00120583, "aw": 0.00059647, "zhd_m": 2.2473, "zwd_m": 0.0470, "mjd": 56654.0, "lat_deg": 45.9555,
                "rows": [  # el_deg, mfh, mfw, (zhd mfh + zwd mfw)/c [s], vmf1_ht(h = 1000 m) mfh
                    [5, 10.165392706, 10.733253066, 7.788438e-08, 10.187364756],
                    [10, 5.558042001, 5.654510585, 4.255060e-08, 5.561985999],
                    [20, 2.898058175, 2.910865790, 2.218073e-08, 2.898588600],
                    [45, 1.412525724, 1.413374472, 1.081014e-08, 1.412560921],
                    [90, 1.0, 1.0, 7.652961e-09, 1.0],
                ],
                "south": {"lat_deg": -35.0, "el_deg": 10, "mfh": 5.558113253, "mfw": 5.654510585},
            },
        },
    }  # fmt: skip

    # ---- VMF3
    text = (tuwien / "vmf3.m").read_text(encoding="latin-1")
    tab = {f"{ab}_{p}": matlab_matrix(text, f"{ab}_{p}") for ab in ("anm", "bnm") for p in ("bh", "bw", "ch", "cw")}
    assert all(t.shape == (91, 5) for t in tab.values())
    cases = []
    for k in range(40):
        ah, aw = rng.uniform(0.00115, 0.00130), rng.uniform(0.00035, 0.00075)
        mjd = rng.uniform(51544.0, 62000.0) if k % 4 else float(rng.integers(51544, 62000))
        lat = math.asin(rng.uniform(-1, 1))
        lon = rng.uniform(-math.pi, 2 * math.pi)
        zd = math.radians(rng.uniform(0.0, 87.0))
        h = rng.uniform(-50.0, 5000.0)
        mfh, mfw = vmf3(tab, ah, aw, mjd, lat, lon, zd)
        mfh_ht, _ = vmf3(tab, ah, aw, mjd, lat, lon, zd, h)
        cases.append({"ah": ah, "aw": aw, "mjd": mjd, "lat": lat, "lon": lon, "zd": zd, "h_ell": h, "mfh": mfh, "mfw": mfw, "mfh_ht": mfh_ht})
    out["vmf3"] = cases

    # ---- GPT3
    grid = np.loadtxt(tuwien / "gpt3_5.grd", comments="%")
    assert grid.shape == (2592, 64)
    pts = [  # special geometry first: polar caps, longitude wrap, on a node, negative longitude
        (56141.0, math.radians(48.2), math.radians(16.37), 156.0),
        (58849.5, math.radians(89.0), math.radians(200.0), 10.0),
        (58849.5, math.radians(-88.9), math.radians(-30.0), 2800.0),
        (59000.25, math.radians(-31.05), math.radians(359.0), 250.0),
        (59000.25, math.radians(-31.05), math.radians(-1.0), 250.0),
        (60310.75, math.radians(12.5), math.radians(2.5), 0.0),
        (60310.75, math.radians(35.43), math.radians(-116.89), 1000.0),
        (60676.0, math.radians(-25.89), math.radians(27.69), 1415.0),
        (60675.999, math.radians(64.0), math.radians(182.4), 5000.0),
    ]
    for _ in range(31):
        pts.append((rng.uniform(51544.0, 62000.0), math.asin(rng.uniform(-1, 1)), rng.uniform(-math.pi, 2 * math.pi), rng.uniform(-100.0, 4500.0)))
    out["gpt3"] = [{"mjd": m, "lat": la, "lon": lo, "h_ell": h, **{k: float(v) for k, v in gpt3(grid, m, la, lo, h).items()}} for m, la, lo, h in pts]

    # ---- slant delays from the real V3GR site file of 2013-12-28
    ell = {}
    for line in (ROOT / "crates/doppio-media/tests/data/vlbi.ell").read_text().splitlines():
        if not line.startswith(("%", "#", "!")) and len(line.split()) >= 4:
            ell[line[:8].strip()] = [float(x) for x in line[8:].split()[:3]]
    rec = {}
    for line in (ROOT / "crates/doppio-media/tests/data/2013362.v3gr_r").read_text().splitlines():
        rec.setdefault(line[:8].strip(), []).append([float(x) for x in line[8:].split()])
    slant = []
    for name in ("ONSALA60", "WETTZELL", "HARTRAO", "HOBART26", "YEBES40M", "BADARY", "KOKEE", "FORTLEZA"):
        r = np.array(rec[name])  # mjd ah aw zhd zwd p T e Gn_h Ge_h Gn_w Ge_w
        lat, lon, h = math.radians(ell[name][0]), math.radians(ell[name][1]), ell[name][2]
        for _ in range(3):
            mjd = rng.uniform(r[0, 0], r[-1, 0])
            az, elv = rng.uniform(0, 2 * math.pi), math.radians(rng.uniform(5.0, 89.0))
            v = [np.interp(mjd, r[:, 0], r[:, j]) for j in range(12)]
            mfh, mfw = vmf3(tab, v[1], v[2], mjd, lat, lon, math.pi / 2 - elv)
            mg = lambda c: 1.0 / (math.sin(elv) * math.tan(elv) + c)
            grad = mg(0.0031) * (v[8] * math.cos(az) + v[9] * math.sin(az)) + mg(0.0007) * (v[10] * math.cos(az) + v[11] * math.sin(az))
            slant.append({
                "station": name, "lat": lat, "lon": lon, "h_ell": h, "mjd": mjd, "az": az, "el": elv,
                "hydrostatic_m": v[3] * mfh, "wet_m": v[4] * mfw, "gradient_m": grad * 1e-3,
                "p_hPa": v[5], "T_C": v[6], "e_hPa": v[7],
            })  # fmt: skip
    out["slant"] = slant

    # ---- the GPT3 fallback chain: GPT3 -> saasthyd.f / asknewet.f -> vmf3_ht -> Chen & Herring
    chain = []
    for m, la, lo, h in pts[:1] + pts[3:5] + pts[6:8] + pts[9:16]:
        g = gpt3(grid, m, la, lo, h)
        az, elv = rng.uniform(0, 2 * math.pi), math.radians(rng.uniform(5.0, 89.0))
        zhd = 0.0022768 * g["p_hPa"] / (1 - 0.00266 * math.cos(2 * la) - 0.28e-6 * h)  # saasthyd.f
        k1, k2, k3 = 77.604, 64.79, 377600.0  # asknewet.f
        zwd = 1e-6 * (k2 - k1 * 18.0152 / 28.9644 + k3 / g["Tm_K"]) * (8.3143 / 28.965e-3) / (g["la"] + 1) / 9.80665 * g["e_hPa"]
        mfh, mfw = vmf3(tab, g["ah"], g["aw"], m, la, lo, math.pi / 2 - elv, h)
        mg = lambda c: 1.0 / (math.sin(elv) * math.tan(elv) + c)
        grad = mg(0.0031) * (g["Gn_h_m"] * math.cos(az) + g["Ge_h_m"] * math.sin(az)) + mg(0.0007) * (g["Gn_w_m"] * math.cos(az) + g["Ge_w_m"] * math.sin(az))
        chain.append({"mjd": m, "lat": la, "lon": lo, "h_ell": h, "az": az, "el": elv, "zhd_m": zhd, "zwd_m": zwd,
                      "hydrostatic_m": zhd * mfh, "wet_m": zwd * mfw, "gradient_m": grad})  # fmt: skip
    out["gpt3_chain"] = chain

    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(out, indent=1) + "\n")
    print(f"wrote {OUT} ({OUT.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
