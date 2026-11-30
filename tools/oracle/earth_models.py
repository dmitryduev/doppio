"""Independent Python implementations of the doppio-earth models, used by the oracle generators.

Independent of the Rust code in everything but the published coefficient tables: fundamental
arguments and GMST come from ERFA (pyerfa), the IERS tables are read from the Fortran sources at
run time, interpolation is done with plain Python floats.

Time arguments are (MJD day, seconds of day) pairs so that no precision is lost.
"""
import math
import sys
from pathlib import Path

import erfa
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from earth_tables import IERS, data_blocks  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
AS2R = erfa.DAS2R
UAS = AS2R * 1e-6
DAY = 86400.0


def centuries(day, sec):
    return ((day - 51544) + (sec / DAY - 0.5)) / 36525.0


def tai_minus_utc(mjd):
    """TAI-UTC [s] on UTC day `mjd` (ERFA leap-second table)."""
    iy, im, id_, _ = erfa.jd2cal(2400000.5, float(mjd))
    return float(erfa.dat(iy, im, id_, 0.0))


def tide_args(tt, ut1):
    """(GMST+pi, l, l', F, D, Omega) [rad]; tt, ut1 = (day, sec)."""
    t = centuries(*tt)
    gmst = erfa.gmst82(2400000.5 + ut1[0], ut1[1] / DAY)
    return np.array([gmst + math.pi, erfa.fal03(t), erfa.falp03(t), erfa.faf03(t), erfa.fad03(t), erfa.faom03(t)])


# --- zonal tides (RG_ZONT2 table) ----------------------------------------------------------------
_b = data_blocks(IERS / "ch8/RG_ZONT2.F")
ZON_ARG = np.array(sum(_b[0:4], [])).reshape(62, 5)
ZON_TIDE = np.array(sum(_b[4:8], [])).reshape(62, 6)


def zonal(tt):
    """UT1 - UT1R [s] and LOD - LODR [s] at tt = (day, sec)."""
    t = centuries(*tt)
    arg = ZON_ARG @ np.array([erfa.fal03(t), erfa.falp03(t), erfa.faf03(t), erfa.fad03(t), erfa.faom03(t)])
    dut = np.sum(ZON_TIDE[:, 0] * np.sin(arg) + ZON_TIDE[:, 1] * np.cos(arg)) * 1e-4
    dlod = np.sum(ZON_TIDE[:, 2] * np.cos(arg) + ZON_TIDE[:, 3] * np.sin(arg)) * 1e-5
    return float(dut), float(dlod)


# --- libration (PMSDNUT2 diurnal rows, UTLIBR) ---------------------------------------------------
PM_LIB = np.array(data_blocks(IERS / "ch5/PMSDNUT2.F")[1]).reshape(10, 11)
UT_LIB = np.array(data_blocks(IERS / "ch5/UTLIBR.F")[0]).reshape(11, 11)


def libration(tt, ut1):
    """(dx [rad], dy [rad], dut1 [s], dlod [s])."""
    a = tide_args(tt, ut1)
    ang = PM_LIB[:, 0:6] @ a
    dx = np.sum(PM_LIB[:, 7] * np.sin(ang) + PM_LIB[:, 8] * np.cos(ang))
    dy = np.sum(PM_LIB[:, 9] * np.sin(ang) + PM_LIB[:, 10] * np.cos(ang))
    ang = UT_LIB[:, 0:6] @ a
    dut = np.sum(UT_LIB[:, 7] * np.sin(ang) + UT_LIB[:, 8] * np.cos(ang))
    dlod = np.sum(UT_LIB[:, 9] * np.sin(ang) + UT_LIB[:, 10] * np.cos(ang))
    return float(dx * UAS), float(dy * UAS), float(dut * 1e-6), float(dlod * 1e-6)


# --- harmonic HF-EOP tables ("IERS format") -------------------------------------------------------
def read_hf_table(path):
    rows = [l.split() for l in Path(path).read_text().splitlines() if l.strip() and not l.startswith("#")]
    return np.array([[float(v) for v in r[1:7]] for r in rows]), np.array([[float(v) for v in r[9:17]] for r in rows])


def hf_eval(table, tt, ut1):
    """(dx [rad], dy [rad], dut1 [s], dlod [s]) of a harmonic table at tt, ut1."""
    mult, coef = table
    ang = mult @ tide_args(tt, ut1)
    s, c = np.sin(ang), np.cos(ang)
    v = [float(np.sum(coef[:, 2 * k] * s + coef[:, 2 * k + 1] * c)) for k in range(4)]
    return v[0] * UAS, v[1] * UAS, v[2] * 1e-6, v[3] * 1e-6


DESAI = read_hf_table(ROOT / ".notes/downloads/hfeop/models/desai_model_jgrb51665-sup-0002-ds01.txt")


# --- IERS 2010 ortho-weights (ORTHO_EOP / CNMTX) --------------------------------------------------
_c = data_blocks(IERS / "ch8/CNMTX.F")
ORTHO_SP = np.array(_c[0]).reshape(2, 6)
_l = [t for blk in _c[4:9] for t in blk]
ORTHO_LINES = [(int(_l[6 * j + 1]), _l[6 * j + 2], _l[6 * j + 3], _l[6 * j + 4]) for j in range(71)]
ORTHOW = np.array(data_blocks(IERS / "ch8/ORTHO_EOP.F")[0]).reshape(3, 12)


def ortho(mjd):
    """(dx [rad], dy [rad], dut1 [s], partials h[12]) of the Ray et al. (1994) ortho-weight model."""
    anm = np.zeros((3, 3))  # [m, k + 1]
    bnm = np.zeros((3, 3))
    for k in (-1, 0, 1):
        dt60 = (mjd - k * 2.0) - 37076.5
        for m, hs, phase, freq in ORTHO_LINES:
            pinm = ((2 + m) % 2) * math.tau / 4.0
            alpha = math.fmod(phase - pinm, math.tau) + math.fmod(freq * dt60, math.tau)
            anm[m, k + 1] += hs * math.cos(alpha)
            bnm[m, k + 1] -= hs * math.sin(alpha)
    h = []
    for m in (1, 2):
        sp = ORTHO_SP[m - 1]
        ap, am = anm[m, 2] + anm[m, 0], anm[m, 2] - anm[m, 0]
        bp, bm = bnm[m, 2] + bnm[m, 0], bnm[m, 2] - bnm[m, 0]
        p = [sp[0] * anm[m, 1], sp[1] * anm[m, 1] - sp[2] * ap, sp[3] * anm[m, 1] - sp[4] * ap + sp[5] * bm]
        q = [sp[0] * bnm[m, 1], sp[1] * bnm[m, 1] - sp[2] * bp, sp[3] * bnm[m, 1] - sp[4] * bp - sp[5] * am]
        for k in range(3):
            h += [p[k], q[k]]
    e = ORTHOW @ np.array(h)
    return float(e[0] * UAS), float(e[1] * UAS), float(e[2] * 1e-6), h


# --- daily EOP interpolation -----------------------------------------------------------------------
def lagrange(xs, ys, x):
    p = 0.0
    for i in range(len(xs)):
        li = 1.0
        for j in range(len(xs)):
            if j != i:
                li *= (x - xs[j]) / (xs[i] - xs[j])
        p += ys[i] * li
    return p


def eop_at(rows, day, sec, legacy=False):
    """Interpolate a daily series to UTC (day, sec).

    rows: {mjd: dict(xp, yp, ut1_utc, lod, dx, dy)} in SI units. Returns dict(xp, yp, ut1_tai, lod,
    dx, dy). Default: 4-point Lagrange over elapsed TAI seconds of x, y, dX, dY, LOD and of
    UT1R - TAI (zonal tides removed at the nodes and restored at the epoch). legacy: UT1 - UTC is
    interpolated over the UTC MJD, no regularisation (pypride eop_iers).
    """
    mjds = sorted(rows)
    i0 = min(max(day - mjds[0] - 1, 0), len(mjds) - 4)
    nodes = mjds[i0 : i0 + 4]
    dat = tai_minus_utc(day)
    if legacy:
        xs = [(m - day) * DAY - sec for m in nodes]
    else:
        xs = [(m - day) * DAY - sec + tai_minus_utc(m) - dat for m in nodes]
    out = {k: lagrange(xs, [rows[m][k] for m in nodes], 0.0) for k in ("xp", "yp", "lod", "dx", "dy")}
    if legacy:
        out["ut1_tai"] = lagrange(xs, [rows[m]["ut1_utc"] for m in nodes], 0.0) - dat
    else:
        tt = lambda d, s: (d, s + tai_minus_utc(d) + 32.184)  # noqa: E731
        ut1r = [rows[m]["ut1_utc"] - tai_minus_utc(m) - zonal(tt(m, 0.0))[0] for m in nodes]
        out["ut1_tai"] = lagrange(xs, ut1r, 0.0) + zonal(tt(day, sec))[0]
    return out


def norm(day, sec):
    """Normalise (day, sec) to 0 <= sec < 86400."""
    k = math.floor(sec / DAY)
    return int(day + k), sec - k * DAY


def tt_to_utc(tt):
    """TT (day, sec) -> UTC (day, sec); sec reaches 86400.x inside a leap second."""
    d, s = norm(tt[0], tt[1] - 32.184)  # TAI
    for u in (d, d - 1):
        utc_sec = (d - u) * DAY + s - tai_minus_utc(u)
        if utc_sec >= 0.0:
            return u, utc_sec
    raise ValueError(tt)


def utc_to_tt(utc):
    return norm(utc[0], utc[1] + tai_minus_utc(utc[0]) + 32.184)


def c2t(xys, tt, ut1, xp, yp, dx, dy):
    """Celestial-to-terrestrial matrix (ERFA, CIO based) from model (X, Y, s) and explicit EOP."""
    rc2i = erfa.c2ixys(xys[0] + dx, xys[1] + dy, xys[2])
    era = erfa.era00(2400000.5 + ut1[0], ut1[1] / DAY)
    rpom = erfa.pom00(xp, yp, erfa.sp00(2400000.5 + tt[0], tt[1] / DAY))
    return erfa.c2tcio(rc2i, era, rpom)


def read_c04(path):
    """Minimal independent reader of both C04 layouts -> {mjd: SI dict} (plus the raw sigma of x)."""
    rows = {}
    for line in Path(path).read_text().splitlines():
        f = line.split()
        if line.startswith("#") or not f or not (len(f[0]) == 4 and f[0].isdigit()):
            continue
        v = [float(x) for x in f]
        if len(f) == 16:
            mjd, x, y, ut, lod, dx, dy, ex = v[3], v[4], v[5], v[6], v[7], v[8], v[9], v[10]
        else:
            mjd, x, y, ut, lod, dx, dy, ex = v[4], v[5], v[6], v[7], v[12], v[8], v[9], v[13]
        rows[int(mjd)] = dict(xp=x * AS2R, yp=y * AS2R, ut1_utc=ut, lod=lod, dx=dx * AS2R, dy=dy * AS2R, ex=ex)
    return rows
