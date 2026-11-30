"""Real-data fixture for the Doppler model of doppio-model: ESA Mars Express, two-way X-band
Doppler at New Norcia on 2013-12-29 (the GR035 / Phobos fly-by day), MaRS level-2 closed-loop
file, with the real geometry tabulated from SPICE kernels so that the Rust test needs no kernel.

Contents:
  * observations: ten consecutive 1-s counts averaged into one 10-s count: UTC receive tag
    (centre of the count), uplink frequency, observed sky frequency, the MaRS troposphere
    correction, and the prediction of the independent SPICE oracle
    (.notes/oracles/oracle_doppler.py, variant C: differenced round-trip light time with station
    proper time and solar Shapiro delay);
  * tables for cubic Hermite interpolation: barycentric states of the 11 gravitating bodies
    (DE405, the ephemeris of the ESOC orbit), of Mars Express relative to the Mars barycentre
    (ESOC ORMM SPK, smoothed) and the GCRS state of New Norcia (ITRF93 high-precision Earth
    orientation, smoothed), all in SI units.
    Body and spacecraft tables are tagged in TDB seconds past J2000, the station table in TT.

usage: model_doppler_mex.py <out.json> <L2 tab> <kernel> [<kernel> ...]
"""
import json
import sys

import numpy as np
import spiceypy as sp

out, tab, kernels = sys.argv[1], sys.argv[2], sys.argv[3:]
for k in kernels:
    sp.furnsh(k)
C = sp.clight() * 1e3
M2 = 880.0 / 749.0
STA, SC = "398990", "-41"
BODIES = [10, 1, 2, 399, 301, 4, 5, 6, 7, 8, 9]
GM = {b: sp.bodvrd(str(b), "GM", 1)[1][0] * 1e9 for b in BODIES}  # km^3/s^2 -> m^3/s^2
GMS = GM[10]


def tdb_minus_tt(tt):  # the one-term model SPICE itself uses (argument: seconds past J2000)
    m = 6.239996 + 1.99096871e-7 * tt
    return 1.657e-3 * np.sin(m + 1.671e-2 * np.sin(m))


def state(body, et, center="0"):
    return sp.spkezr(body, et, "J2000", "NONE", center)[0] * 1e3


# --- the SPICE oracle (same logic as .notes/oracles/oracle_doppler.py, variant C) ---------------
def shapiro(et_a, a, et_b, b):
    ra, rb = sp.spkpos(a, et_a, "J2000", "NONE", "10")[0] * 1e3, sp.spkpos(b, et_b, "J2000", "NONE", "10")[0] * 1e3
    r1, r2, rho = np.linalg.norm(ra), np.linalg.norm(rb), np.linalg.norm(rb - ra)
    return 2 * GMS / C**3 * np.log((r1 + r2 + rho) / (r1 + r2 - rho))


def station_term(et):
    return float(state("399", et)[3:] @ state(STA, et, "399")[:3]) / C**2


def round_trip(et3):
    lt_dn = sp.spkezr(SC, et3, "J2000", "CN", STA)[1]
    lt_dn += shapiro(et3 - lt_dn, SC, et3, STA)
    et2 = et3 - lt_dn
    lt_up = sp.spkezr(STA, et2, "J2000", "CN", SC)[1]
    lt_up += shapiro(et2 - lt_up, STA, et2, SC)
    return lt_dn + lt_up


def oracle_ratio(tai3, half=0.5):
    ea, eb = sp.unitim(tai3 - half, "TAI", "TDB"), sp.unitim(tai3 + half, "TAI", "TDB")
    ra, rb = round_trip(ea), round_trip(eb)
    d3 = eb - ea
    d1 = d3 - (rb - ra)
    d3 -= (tdb_minus_tt(eb) - tdb_minus_tt(ea)) + (station_term(eb) - station_term(ea))
    d1 -= (tdb_minus_tt(eb - rb) - tdb_minus_tt(ea - ra)) + (station_term(eb - rb) - station_term(ea - ra))
    return d1 / d3, rb


# --- observations: ten consecutive 1-s counts averaged into one 10-s count ------------------------
COUNT = 10.0
rows = [l.split() for l in open(tab, encoding="latin-1")]
rows = [r for r in rows if "T02:10:00" <= r[1][10:] <= "T02:50:00"]
obs, et_rx, rts = [], [], []
for i in range(0, len(rows) - 10, 100):
    grp = rows[i:i + 10]
    ets = np.array([sp.utc2et(r[1]) for r in grp])
    if any(float(r[8]) <= 0 for r in grp) or np.abs(np.diff(ets) - 1.0).max() > 1e-6 or len({r[6] for r in grp}) != 1:
        continue
    et = ets.mean()  # centre of the 10-s count
    ratio, rt = oracle_ratio(sp.unitim(et, "TDB", "TAI"), COUNT / 2)
    atm = [float(r[10]) for r in grp]
    obs.append({"utc": sp.et2utc(et, "ISOC", 6), "count": COUNT, "f_uplink": float(grp[0][6]),
                "f_observed": float(np.mean([float(r[8]) for r in grp])),
                "f_mars_predict": float(np.mean([float(r[9]) for r in grp])),
                "mars_troposphere": float(np.mean([0.0 if a < -9 else a for a in atm])),
                "f_oracle": M2 * float(grp[0][6]) * ratio})
    et_rx.append(et)
    rts.append(rt)
et_rx, rts = np.array(et_rx), np.array(rts)


# --- tables --------------------------------------------------------------------------------------
def table(t0, t1, step, fn):
    t = np.arange(np.floor(t0 / step) * step, t1 + step, step)
    return t, np.array([fn(x) for x in t])


def hermite_error(t, s, fn):
    """Max position/velocity error of the cubic Hermite interpolant at the interval mid-points."""
    h = t[1] - t[0]
    p = 0.5 * (s[:-1, :3] + s[1:, :3]) + h / 8 * (s[:-1, 3:] - s[1:, 3:])
    v = 1.5 * (s[1:, :3] - s[:-1, :3]) / h - 0.25 * (s[:-1, 3:] + s[1:, 3:])
    truth = np.array([fn(x) for x in 0.5 * (t[:-1] + t[1:])])
    return np.abs(p - truth[:, :3]).max(), np.abs(v - truth[:, 3:]).max()


span = (et_rx.min() - rts.max() - 200.0, et_rx.max() + 200.0)
doc = {"_generator": "tools/oracle/model_doppler_mex.py (spiceypy %s; DE405, ORMM_T19_131201000000_01033, "
                     "earth_000101_190618_190327.bpc; MaRS L2 %s)" % (sp.tkvrsn("TOOLKIT"), tab.split("/")[-1]),
       "turnaround": [880, 749], "obs": obs, "bodies": []}
for b in BODIES:
    t, s = table(*span, 300.0, lambda x, b=b: state(str(b), x))
    doc["bodies"].append({"id": b, "gm": GM[b], "t0": t[0], "step": 300.0, "states": s.tolist()})
    print("body %4d: %3d nodes, Hermite error %.1e m %.1e m/s" % ((b, len(t)) + hermite_error(t, s, lambda x, b=b: state(str(b), x))), file=sys.stderr)


def smooth(fn, t0, t1, deg, step=1.0):
    """Chebyshev fit of a 3-vector function sampled every `step` s: (state function, rms, max misfit)."""
    t0 = np.floor(t0)
    ts = np.arange(0.0, t1 - t0 + step, step)  # local time: 4.4e8 s of ET would cost 1e-4 m in the fit
    xs = np.array([fn(t0 + x) for x in ts])
    fits = [np.polynomial.Chebyshev.fit(ts, xs[:, i], deg) for i in range(3)]
    miss = np.sqrt(sum((f(ts) - xs[:, i]) ** 2 for i, f in enumerate(fits)))
    fn = lambda x: np.array([f(x - t0) for f in fits] + [f.deriv()(x - t0) for f in fits])
    return fn, float(np.sqrt((miss**2).mean())), float(miss.max())


# Mars Express relative to the Mars barycentre. The position of the ESOC type-19 SPK is a
# sawtooth about a smooth orbit: it jumps by ~0.04 mm (up to 0.4 mm) where the interpolation
# window changes, every ~10 s (its velocity is smooth to 2e-6 m/s). The fixture carries a smooth
# orbit: a Chebyshev fit of the SPK positions with its exact derivative. It is kept planet-centred
# so that interpolation never differentiates 3e-5-m-granular barycentric coordinates.
# (the table also covers the reception epochs: a light-time iteration starts from zero light time)
sc_span = (et_rx.min() - rts.max() / 2 - 80.0, et_rx.max() + 80.0)
sc_rel = lambda x: sp.spkpos(SC, x, "J2000", "NONE", "4")[0] * 1e3
sc_state, rms, worst = smooth(sc_rel, *sc_span, 30)
t, s = table(sc_span[0] + 20.0, sc_span[1] - 20.0, 4.0, sc_state)
doc["spacecraft"] = {"id": -41, "center": 4, "t0": t[0], "step": 4.0, "states": s.tolist()}
vel = np.array([np.linalg.norm(sp.spkezr(SC, x, "J2000", "NONE", "4")[0][3:] * 1e3 - sc_state(x)[3:]) for x in t])
doc["spk_roughness"] = {"position_rms_m": rms, "position_max_m": worst,
                        "velocity_rms_m_s": float(np.sqrt((vel**2).mean())), "velocity_max_m_s": float(vel.max())}
print("MEX      : %3d nodes, Hermite error %.1e m %.1e m/s" % ((len(t),) + hermite_error(t, s, sc_state)), file=sys.stderr)
print("           SPK position minus smooth fit: rms %.1e max %.1e m; SPK velocity minus d(fit)/dt: rms %.1e max %.1e m/s"
      % (rms, worst, doc["spk_roughness"]["velocity_rms_m_s"], vel.max()), file=sys.stderr)
# Station: GCRS state as a function of TT; SPICE evaluates Earth orientation at ET = TT + (TDB-TT).
# Smoothed the same way: the rotation angle of the binary PCK is quantised at 7e-12 rad (5e-5 m).
site, rms, worst = smooth(lambda tt: state(STA, tt + tdb_minus_tt(tt), "399")[:3], span[0] - 40.0, span[1] + 40.0, 20, step=2.0)
t, s = table(span[0], span[1], 20.0, site)
doc["station"] = {"name": "New Norcia (398990)", "t0": t[0], "step": 20.0, "states": s.tolist()}
print("NNO      : %3d nodes, Hermite error %.1e m %.1e m/s; SPICE position minus smooth fit: rms %.1e max %.1e m"
      % ((len(t),) + hermite_error(t, s, site) + (rms, worst)), file=sys.stderr)
res = np.array([o["f_observed"] - o["f_oracle"] for o in obs])
print("%d obs %s .. %s: observed - SPICE oracle: mean %+.4f Hz, sd %.4f" % (len(obs), obs[0]["utc"], obs[-1]["utc"], res.mean(), res.std()), file=sys.stderr)
json.dump(doc, open(out, "w"), separators=(",", ":"))
