"""Real-data fixture for the far-field consensus model of doppio-model: a priori quantities and
Calc 11 theoretical delays of IVS sessions (vgosDB), following .notes/oracles/oracle_calc.py.

Per observation: GCRS station vectors (Calc's crust-fixed -> J2000 matrix times the a priori
coordinates), source direction, Earth barycentric state, Sun and Moon (as stored by Calc, DE405)
and the planets (DE440 via jplephem; Calc includes Mercury..Neptune in its bending), and three
expected values:
  bend_sun  Calc's solar gravitational delay                      (eq. 11.1, Sun)
  bend      Calc's total gravitational delay (Sun, Earth, Moon, planets)
  delay     Calc's theoretical delay minus the tidal displacement and axis-offset
            contributions, i.e. the consensus delay (11.9) for the rigid a priori geometry

usage: model_consensus.py <out.json> <vgosdb_dir>:<n_obs> [...]     (needs numpy, scipy, erfa, jplephem)
"""
import glob
import json
import sys

import erfa
import numpy as np
from jplephem.spk import SPK
from scipy.io import netcdf_file

C = 299792458.0
GMS, GME = 1.32712442099e20, 3.986004418e14  # Calc 11
GM = {1: 22031.868551e9, 2: 324858.592e9, 4: 42828.375816e9, 5: 126712764.1e9, 6: 37940584.8418e9,
      7: 5794556.4e9, 8: 6836527.10058e9, 301: 4902.800118e9}  # DE440 [m^3/s^2]
KERNEL = SPK.open("data/kernels/de440s.bsp")


def bary(body, jd1, jd2):
    def seg(a, b):
        p, v = KERNEL[a, b].compute_and_differentiate(jd1, jd2)
        return np.array(p) * 1e3, np.array(v) * 1e3 / 86400.0
    if body == 399:
        (p, v), (p2, v2) = seg(0, 3), seg(3, 399)
        return p + p2, v + v2
    return seg(0, body)


def session(path, nmax):
    def nc(pat, v):
        f = netcdf_file(sorted(glob.glob(f"{path}/{pat}"))[0], "r", mmap=False)
        var = f.variables[v]
        return var[:].copy(), getattr(var, "REPEAT", None)
    def full(pat, v, n):
        d, rep = nc(pat, v)
        return np.broadcast_to(d, (n,) + d.shape).copy() if rep is not None and d.shape[0] != n else d
    names = lambda a: [bytes(r).decode().strip() for r in a]
    nobs = int(nc("Head.nc", "NumObs")[0][0])
    stn = names(nc("Apriori/Station.nc", "AprioriStationList")[0])
    xyz = nc("Apriori/Station.nc", "AprioriStationXYZ")[0]
    src = names(nc("Apriori/Source.nc", "AprioriSourceList")[0])
    radec = nc("Apriori/Source.nc", "AprioriSource2000RaDec")[0]
    o2s = nc("CrossReference/ObsCrossRef.nc", "Obs2Scan")[0] - 1
    s2s = nc("CrossReference/StationCrossRef.nc", "Scan2Station")[0]
    bl = full("Observables/Baseline.nc", "Baseline", nobs)
    osrc = names(nc("Observables/Source.nc", "Source")[0])
    rot = nc("Scan/Rot-CF2J2K.nc", "Rot-CF2J2K")[0]
    earth = nc("Scan/Ephemeris_*.nc", "EarthXYZ")[0]
    sun = nc("Scan/Ephemeris_*.nc", "SunXYZ")[0]
    moon = nc("Scan/Ephemeris_*.nc", "MoonXYZ")[0]
    ymdhm, sec = nc("Scan/TimeUTC.nc", "YMDHM")[0], nc("Scan/TimeUTC.nc", "Second")[0]
    theo = nc("ObsTheoretical/DelayTheoretical.nc", "DelayTheoretical")[0]
    col = lambda pat, v: full(pat, v, nobs)[:, 0]
    bend, bend_sun = col("ObsCalTheo/Cal-Bend.nc", "Cal-Bend"), col("ObsCalTheo/Cal-BendSun.nc", "Cal-BendSun")
    etide, ptide = col("ObsCalTheo/Cal-EarthTide*.nc", "Cal-EarthTide"), col("ObsCalTheo/Cal-PoleTide_*.nc", "Cal-PoleTide")
    axo = {s: nc(f"{s}/Cal-AxisOffset.nc", "Cal-AxisOffset")[0][:, 0] for s in stn}
    # keep the observations with the strongest bending plus an even subsample
    order = list(np.argsort(-np.abs(bend))[: nmax // 4])
    order += [i for i in np.linspace(0, nobs - 1, nmax).astype(int) if i not in order][: nmax - len(order)]
    out, resid = [], []
    for i in sorted(order):
        sc = o2s[i]
        s1, s2 = (bytes(b).decode().strip() for b in bl[i])
        i1, i2 = stn.index(s1), stn.index(s2)
        m, dm = rot[sc, 0].T, rot[sc, 1].T
        x1, x2, w2 = m @ xyz[i1], m @ xyz[i2], dm @ xyz[i2]
        ra, de = radec[src.index(osrc[i])]
        k = np.array([np.cos(de) * np.cos(ra), np.cos(de) * np.sin(ra), np.sin(de)])
        xe, ve = earth[sc, 0], earth[sc, 1]
        y, mo, d, h, mi = (int(v) for v in ymdhm[sc])
        y += 0 if y > 100 else (2000 if y < 70 else 1900)
        tt = erfa.taitt(*erfa.utctai(*erfa.dtf2d("UTC", y, mo, d, h, mi, float(sec[sc]))))
        pe, pve = bary(399, *tt)
        bodies = [[10, GMS] + list(xe + sun[sc, 0]) + list(ve + sun[sc, 1]),
                  [301, GM[301]] + list(xe + moon[sc, 0]) + list(ve + moon[sc, 1])]
        for b in (1, 2, 4, 5, 6, 7, 8):  # geocentric DE440 vector on Calc's Earth: one barycentre
            p, v = bary(b, *tt)
            bodies.append([b, GM[b]] + [float("%.10e" % c) for c in list(xe + p - pe) + list(ve + v - pve)])
        ax = axo[s2][s2s[sc, i2] - 1] - axo[s1][s2s[sc, i1] - 1]
        delay = theo[i] - etide[i] - ptide[i] + ax
        out.append({"baseline": f"{s1}-{s2}", "source": osrc[i], "k": list(k), "x1": list(x1), "x2": list(x2), "w2": list(w2),
                    "earth_pos": list(xe), "earth_vel": list(ve), "potential": GMS / np.linalg.norm(sun[sc, 0]),
                    "bodies": bodies, "bend_sun": bend_sun[i], "bend": bend[i], "delay": delay})
        # sanity: how Calc composes the delay (bending inside or outside the 11.9 denominator)
        b = x2 - x1
        u = GMS / np.linalg.norm(sun[sc, 0])
        den = 1 + k @ (ve + w2) / C
        geom = (-(k @ b) / C * (1 - 2 * u / C**2 - ve @ ve / (2 * C**2) - ve @ w2 / C**2) - ve @ b / C**2 * (1 + k @ ve / (2 * C))) / den
        resid.append((delay - geom - bend[i], delay - geom - bend[i] / den))
    r = np.array(resid)
    print(path.rstrip("/").split("/")[-1], "obs", len(out), "of", nobs,
          "| delay - (11.9 with bend outside den): rms %.2e max %.2e" % (r[:, 0].std(), np.abs(r[:, 0]).max()),
          "| with bend/den: rms %.2e max %.2e s" % (r[:, 1].std(), np.abs(r[:, 1]).max()), file=sys.stderr)
    return {"session": path.rstrip("/").split("/")[-1], "obs": out}


def clean(o):
    if isinstance(o, dict):
        return {k: clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple, np.ndarray)):
        return [clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    return o


if __name__ == "__main__":
    doc = {"_generator": "tools/oracle/model_consensus.py (Calc 11 quantities of IVS vgosDB sessions; planets DE440)",
           "gm_earth": GME, "sessions": [session(a.split(":")[0], int(a.split(":")[1])) for a in sys.argv[2:]]}
    json.dump(clean(doc), open(sys.argv[1], "w"), separators=(",", ":"))
