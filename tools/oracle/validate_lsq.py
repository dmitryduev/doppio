"""Oracle for crates/doppio-validate/src/lsq.rs (normal equations + Cholesky): numpy.linalg.lstsq (SVD)
on the whitened system for the parameters, 50-digit mpmath for the covariance.

Writes tests/fixtures/lsq.json:
  synthetic  a clock-polynomial + mapping-function design with badly scaled columns (t in seconds,
             t^2 ~ 7e9), 200 observations, 6 parameters: A, y, sigma -> x, covariance, chi2
  intensive  the real thing on the committed Intensive (KOKEE-WETTZELL, 2013-12-29): O - C of the
             ionosphere-free X-band group delay against Calc's theoretical + NMF hydrostatic delay,
             fitted with a quadratic clock and one zenith wet delay per station; data read here
             independently with netCDF4.

usage: .venv/bin/python -I tools/oracle/validate_lsq.py
"""
import json
import os
import sys

import mpmath as mp
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from validate_common import FIXTURES, TEST_DATA, Session  # noqa: E402


def wls(a, y, sigma):
    """x from numpy.linalg.lstsq (SVD) on the whitened system; covariance (A^T W A)^-1 and chi2 from
    50-digit mpmath arithmetic (numpy's inverse of the badly scaled normal matrix is not a reference).
    The two solutions must agree to 1e-6 of the formal errors."""
    aw, yw = a / sigma[:, None], y / sigma
    x, *_ = np.linalg.lstsq(aw, yw, rcond=None)
    mp.mp.dps = 50
    am = mp.matrix(a.tolist())
    w = mp.diag([1 / mp.mpf(float(v)) ** 2 for v in sigma])
    cov = (am.T * w * am) ** -1
    xm = cov * (am.T * w * mp.matrix(y.tolist()))
    assert all(abs(xm[j] - x[j]) < 1e-6 * mp.sqrt(cov[j, j]) for j in range(len(x))), "lstsq vs mpmath"
    res = mp.matrix(y.tolist()) - am * xm
    chi2 = float(sum((res[i] / mp.mpf(float(sigma[i]))) ** 2 for i in range(len(y))))
    wrms = float(np.sqrt(chi2 / (1 / sigma**2).sum()))
    n = len(x)
    return dict(x=x.tolist(), cov=[float(cov[j, k]) for j in range(n) for k in range(n)], chi2=chi2, wrms=wrms)


def synthetic():
    rng = np.random.default_rng(42)
    m = 200
    t = np.sort(rng.uniform(0, 86400.0, m))
    el1, el2 = rng.uniform(0.1, 1.5, m), rng.uniform(0.1, 1.5, m)
    a = np.column_stack([np.ones(m), t, t * t, 1 / np.sin(el2), -1 / np.sin(el1), np.sin(2 * np.pi * t / 86400.0)])
    x_true = np.array([3e-7, -2e-13, 4e-19, 2.5e-10, 4e-10, 1e-11])
    sigma = rng.uniform(1e-11, 6e-11, m)
    y = a @ x_true + sigma * rng.standard_normal(m)
    return dict(n=6, a=a.reshape(-1).tolist(), y=y.tolist(), sigma=sigma.tolist(), **wls(a, y, sigma))


def intensive():
    s = Session(os.path.join(TEST_DATA, "20131229-i13363"))
    nobs = int(s.var("", "Head", "NumObs")[0])
    stn = s.text("Apriori", "Station", "AprioriStationList")
    bl = np.array(s.text("Observables", "Baseline", "Baseline", rows=nobs)).reshape(nobs, 2)
    assert (bl[:, 0] == stn[0]).all() and (bl[:, 1] == stn[1]).all()  # single baseline, scans == obs
    sec = s.var("Observables", "TimeUTC", "YMDHM")[:, 3] * 3600.0 + s.var("Observables", "TimeUTC", "YMDHM")[:, 4] * 60.0 + s.var("Observables", "TimeUTC", "Second")
    obs = s.var("ObsEdit", "GroupDelayFull", "GroupDelayFull", band="X")
    sig = s.var("Observables", "GroupDelay", "GroupDelaySig", band="X")
    iono = s.var("ObsDerived", "Cal-SlantPathIonoGroup", "Cal-SlantPathIonoGroup", band="X")[:, 0]
    iosig = s.var("ObsDerived", "Cal-SlantPathIonoGroup", "Cal-SlantPathIonoGroupSigma", band="X")[:, 0]
    theo = s.var("ObsTheoretical", "DelayTheoretical", "DelayTheoretical")
    flag = s.var("ObsEdit", "Edit", "DelayFlag", rows=nobs)
    # this session is db2vgosDB-made: station terms are stored negated
    dry = [-s.var(n, "Cal-SlantPathTropDry", "Cal-SlantPathTropDry", station=True)[:, 0] for n in stn]
    mw = [-s.var(n, "Part-ZenithPathTropWet", "Part-ZenithPathTropWet", station=True)[:, 0] for n in stn]
    assert (dry[0] > 0).all() and (mw[0] > 1).all()
    good = flag == 0
    t = sec - sec[good].mean()

    def fit(iono_sign, dry_sign):
        omc = obs - iono_sign * iono - theo - dry_sign * (dry[1] - dry[0])
        a = np.column_stack([np.ones(nobs), t, t * t, mw[1], -mw[0]])
        sigma = np.hypot(sig, iosig)
        return dict(omc=omc[good].tolist(), **wls(a[good], omc[good], sigma[good]))

    out = fit(1.0, 1.0)
    out.update(t=t[good].tolist(), nobs=int(good.sum()), wrms_wrong_iono_sign=fit(-1.0, 1.0)["wrms"], zwd_wrong_dry_sign=fit(1.0, -1.0)["x"][3:], wrms_no_iono=fit(0.0, 1.0)["wrms"])
    print("intensive: %d good obs, clock offset %.3f us, rate %.3e, zwd %s ps, wrms %.1f ps (wrong iono sign: %.1f ps, no iono: %.1f ps; wrong dry sign -> zwd %s ps)" % (
        out["nobs"], out["x"][0] * 1e6, out["x"][1], np.round(np.array(out["x"][3:]) * 1e12, 1), out["wrms"] * 1e12, out["wrms_wrong_iono_sign"] * 1e12, out["wrms_no_iono"] * 1e12, np.round(np.array(out["zwd_wrong_dry_sign"]) * 1e12, 1)))
    return out


def main():
    out = dict(synthetic=synthetic(), intensive=intensive())
    path = os.path.join(FIXTURES, "lsq.json")
    json.dump(out, open(path, "w"), separators=(",", ":"), allow_nan=False)
    print(path, os.path.getsize(path), "bytes; synthetic chi2/dof %.3f" % (out["synthetic"]["chi2"] / 194))


if __name__ == "__main__":
    main()
