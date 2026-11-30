#!/usr/bin/env python3
"""Independent checks behind three explanations of docs/verification/calc_end_to_end.md.

Not a fixture generator: it prints numbers that the Rust experiment
(crates/doppio-validate/examples/calc_end_to_end.rs) relies on but cannot check itself.

  1. Calc's per-scan a-priori UT1 and polar motion are a cubic spline of its daily table
     (Solve/CalcERP) evaluated TT - UTC late, i.e. with TT as the time argument.
     With --finals <finals2000A.all> also: the table itself is USNO finals at 0h UTC.
  2. Calc 11 stores X, Y, s of the series form of IAU 2006/2000A (ERFA xy06 + s06); the form
     via the bias-precession-nutation matrix (xys06a, what doppio uses) differs by < 1 uas.
  3. Calc 10 computes ocean loading with the 11-term harmonic formula of the IERS 1996
     Conventions (ARG2, no nodal modulation): its stored vertical displacement is reproduced.

Usage: .venv/bin/python -I tools/oracle/validate_calc_end_to_end.py [--data DIR] [--finals FILE]
Needs numpy, scipy, netCDF4, pyerfa. DIR defaults to .notes/downloads/vgosdb.
"""
import argparse
import glob
import os

import erfa
import netCDF4
import numpy as np
from scipy.interpolate import CubicSpline

SESSIONS = ["20110325-i11084", "20131229-i13363", "20131230-r1618", "20261109-r11285", "20261120-i26324"]
MAS = np.pi / 180 / 3600e3


def var(path, name):
    return np.asarray(netCDF4.Dataset(path)[name][:])


def scan_times(path):
    """UTC of the scans as two-part Julian dates, and TAI - UTC [s]."""
    ymdhm, sec = var(path, "YMDHM"), var(path, "Second")
    jd = [erfa.dtf2d("UTC", *[int(v) for v in row], float(s)) for row, s in zip(ymdhm, sec)]
    y, m, d = [int(v) for v in ymdhm[0][:3]]
    return np.array(jd), erfa.dat(y, m, d, 0.0)


def eop_time_tag(session, finals):
    erp = session + "/Solve/CalcERP.nc"
    start = var(erp, "UT1ArrayInfo")[0] - 2400000.5
    ut1, wob = -var(erp, "UT1Values"), var(erp, "WobValues")
    nodes = start + np.arange(len(ut1))
    jd, dat = scan_times(session + "/Scan/TimeUTC.nc")
    mjd = (jd[:, 0] - 2400000.5) + jd[:, 1]
    apriori = session + "/Scan/ERPApriori.nc"
    calc_ut1, calc_pm = var(apriori, "UT1").ravel(), var(apriori, "PolarMotion") / MAS
    for label, shift in [("UTC", 0.0), ("TAI", dat), ("TT", dat + 32.184)]:
        t = mjd + shift / 86400
        d = (calc_ut1 - CubicSpline(nodes, ut1)(t)) * 1e6
        dx = (calc_pm[:, 0] - CubicSpline(nodes, wob[:, 0])(t)) * 1e3
        dy = (calc_pm[:, 1] - CubicSpline(nodes, wob[:, 1])(t)) * 1e3
        print(f"    table read at {label:3}: Calc a priori - spline: UT1 {d.mean():+.4f} us (max {abs(d).max():.4f}),"
              f" xp {dx.mean():+.3f} uas, yp {dy.mean():+.3f} uas")
    if finals:
        days = nodes.astype(int)
        usno = np.array([finals[d] - erfa.dat(*erfa.jd2cal(2400000.5, float(d))[:3], 0.0) for d in days])
        at_utc = (ut1 - usno) * 1e6
        # what the table would hold if it were tabulated at 0h TT
        wide = np.arange(days[0] - 3, days[-1] + 4)
        spline = CubicSpline(wide.astype(float), [finals[d] - erfa.dat(*erfa.jd2cal(2400000.5, float(d))[:3], 0.0) for d in wide])
        at_tt = (ut1 - spline(nodes - (dat + 32.184) / 86400)) * 1e6
        print(f"    table - finals2000A at 0h UTC: median {np.median(at_utc):+.2f} us;"
              f" at 0h TT: median {np.median(at_tt):+.2f} us (first 8 rows at UTC: {np.round(at_utc[:8], 1)})")


def cip_series(session):
    path = glob.glob(session + "/Scan/NutationNRO_k*.nc")[0]
    if "IAU2006" not in path:
        print("    X, Y, s: Calc 10 (IAU 2000A), not compared")
        return
    xys = var(path, "NutationNRO")[:, :3] if var(path, "NutationNRO").ndim == 2 else var(path, "NutationNRO").reshape(-1, 6)[:, :3]
    jd, dat = scan_times(session + "/Scan/TimeUTC.nc")
    series, matrix = [], []
    for (d1, d2), calc in zip(jd, xys):
        t1, t2 = erfa.taitt(*erfa.utctai(d1, d2))
        x, y = erfa.xy06(t1, t2)
        series.append(np.array([x, y, erfa.s06(t1, t2, x, y)]) - calc)
        matrix.append(np.array(erfa.xys06a(t1, t2)) - calc)
    uas = MAS * 1e-3
    print(f"    X, Y, s: xy06/s06 - Calc max {np.abs(series).max() / uas:.2e} uas;"
          f" xys06a - Calc max {np.abs(matrix).max() / uas:.3f} uas")


SPEED = np.array([1.40519e-4, 1.45444e-4, 1.37880e-4, 1.45842e-4, .72921e-4, .67598e-4, .72523e-4, .64959e-4,
                  .053234e-4, .026392e-4, .003982e-4])
ANGFAC = np.array([[2, -2, 0, 0], [0, 0, 0, 0], [2, -3, 1, 0], [2, 0, 0, 0], [1, 0, 0, .25], [1, -2, 0, -.25],
                   [-1, 0, 0, -.25], [1, -3, 1, -.25], [0, 2, 0, 0], [0, 1, -1, 0], [2, 0, 0, 0]])


def arg2(year, doy, seconds):
    """Angular arguments of the 11 tides (IERS Conventions 1996, ARG2.F)."""
    icapd = doy + 365 * (year - 1975) + (year - 1973) // 4
    capt = (27392.500528 + 1.000000035 * icapd) / 36525.0
    dtr = np.pi / 180
    h0 = (279.69668 + (36000.768930485 + 3.03e-4 * capt) * capt) * dtr
    s0 = (((1.9e-6 * capt - .001133) * capt + 481267.88314137) * capt + 270.434358) * dtr
    p0 = (((-1.2e-5 * capt - .010325) * capt + 4069.0340329577) * capt + 334.329653) * dtr
    return SPEED * seconds + ANGFAC[:, 0] * h0 + ANGFAC[:, 1] * s0 + ANGFAC[:, 2] * p0 + ANGFAC[:, 3] * 2 * np.pi


def ocean_loading_11_terms(session):
    info = sorted(glob.glob(session + "/Solve/CalcInfo*.nc"))[-1]
    if float(var(info, "CalcVersion")[0]) >= 11:
        print("    ocean loading: Calc 11 (HARDISP), compared in the Rust experiment")
        return
    amp, phase = var(info, "OceanUpAmp"), var(info, "OceanUpPhase")
    stations = [str(s).strip() for s in netCDF4.chartostring(var(session + "/Apriori/Station.nc", "AprioriStationList"))]
    for station in stations:
        ymdhm, sec = var(f"{session}/{station}/TimeUTC.nc", "YMDHM"), var(f"{session}/{station}/TimeUTC.nc", "Second")
        calc = var(f"{session}/{station}/Dis-OceanLoad.nc", "Dis-OceanLoad")[:, 0, 0]
        args = []
        for (y, mo, d, h, mi), s in zip(ymdhm.astype(int), sec):
            doy = int(erfa.cal2jd(y, mo, d)[1] - erfa.cal2jd(y, 1, 1)[1]) + 1
            args.append(arg2(y, doy, h * 3600 + mi * 60 + s))
        args = np.array(args)
        # the coefficient rows are in Calc's site order, not the file's: take the row that fits
        misfit = [np.sqrt(np.mean(((amp[r] * np.cos(args - phase[r])).sum(axis=1) - calc) ** 2)) for r in range(len(amp))]
        row = int(np.argmin(misfit))
        print(f"    ocean loading, 11-term formula - Calc, vertical, {station:8} (row {row}):"
              f" rms {misfit[row] * 1e3:.4f} mm of {np.sqrt(np.mean(calc ** 2)) * 1e3:.2f} mm")


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", default=os.path.join(here, "../../.notes/downloads/vgosdb"))
    ap.add_argument("--finals", help="finals2000A.all (IERS), to compare Calc's EOP table with its source")
    a = ap.parse_args()
    finals = None
    if a.finals:
        finals = {}
        for line in open(a.finals):
            try:
                finals[int(float(line[7:15]))] = float(line[58:68])
            except ValueError:
                pass
    for name in SESSIONS:
        session = os.path.join(a.data, name + "_x", name)
        if not os.path.isdir(session):
            print(f"{name}: not found under {a.data}")
            continue
        print(name)
        eop_time_tag(session, finals)
        cip_series(session)
        ocean_loading_11_terms(session)


if __name__ == "__main__":
    main()
