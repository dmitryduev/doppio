"""Oracle for crates/doppio-validate/src/stage_a.rs: an independent numpy evaluation of the IERS-2010
consensus model fed with the quantities stored in a vgosDB (validate_common.stage_a), compared with
Calc's DelayTheoretical.

Writes tests/fixtures/stage_a.json:
  i13363   per-observation terms of the committed Intensive (tests/data/20131229-i13363)
  sessions per-session residual statistics of every downloaded session, with and without the
           eq. 11.10 atmosphere term (mean / standard deviation / max |.| of DelayTheoretical - model)

usage: .venv/bin/python -I tools/oracle/validate_stage_a.py
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from validate_common import FIXTURES, TEST_DATA, Session, session_dirs, stage_a  # noqa: E402


def st(x):
    return dict(mean=float(x.mean()), rms=float(x.std()), max=float(np.abs(x).max()))


def main():
    r = stage_a(Session(os.path.join(TEST_DATA, "20131229-i13363")))
    out = {"i13363": {k: r[k].tolist() for k in ("geom", "atm1", "axis", "model")}, "sessions": {}}
    for d in session_dirs():
        r = stage_a(Session(d))
        res = r["theo"] - r["model"]
        out["sessions"][os.path.basename(d)] = dict(nobs=r["nobs"], with_atm1=st(res), without_atm1=st(res + r["atm1"]), atm1=st(r["atm1"]))
        print("%-16s nobs %5d  eq.11.9 only: rms %.2e max %.2e | with eq.11.10: mean %+.2e rms %.2e max %.2e" % (
            os.path.basename(d), r["nobs"], (res + r["atm1"]).std(), np.abs(res + r["atm1"]).max(), res.mean(), res.std(), np.abs(res).max()))
    json.dump(out, open(os.path.join(FIXTURES, "stage_a.json"), "w"), indent=0, allow_nan=False)


if __name__ == "__main__":
    main()
