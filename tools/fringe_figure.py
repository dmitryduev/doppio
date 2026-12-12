"""The GR035 fringe figure of docs/VERIFICATION.md: Mars Express and its calibrator on the
Torun-Svetloe baseline (T6-Zc, sub-band 5), fitted by doppio and by frifit as it was in 2015.

    tools/frifit_npy.py <frifit>/exp/gr035/debug/noion/T6Zc.{MEX,J1232-0224}.sub5.npy -o spectra/
    .venv/bin/python tools/fringe_figure.py spectra/ docs/verification/gr035_fringe.svg

Needs the doppio extension (crates/doppio-py: maturin develop), pyarrow and matplotlib.
"""

import pathlib
import sys

import matplotlib

matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pyarrow as pa

import doppio

ROOT = pathlib.Path(__file__).resolve().parents[1]
spectra, out = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2])
exp = doppio.Experiment(ROOT / "crates/doppio-io/tests/data/GR035.vix")
plt.rcParams.update({"font.size": 9, "svg.fonttype": "none", "axes.spines.top": False, "axes.spines.right": False})
fig, (a, b) = plt.subplots(2, 1, figsize=(8, 5.2), sharex=True, constrained_layout=True)
LIM = 0.15
hours = lambda t: (np.array(t["mjd"]) - 56654) * 24 + np.array(t["sec"]) / 3600
for name, colour in [("MEX", "#c2410c"), ("J1232-0224", "#1d4ed8")]:
    d = spectra / f"T6Zc.{name}.sub5"
    new = pa.table(doppio.fringe(d, exp, "T6", "Zc", name, peak="poly9" if name == "MEX" else "parabola"))
    old = pa.table(doppio.fringe(d, exp, "T6", "Zc", name, frifit=["all"]))
    h, flag = hours(new.to_pydict()), np.array(old["flagged"].to_pylist())
    delay = np.array(new["delay"].to_pylist()) * 1e9
    a.plot(h, delay, ".", color=colour, ms=4, label=name)
    a.plot(h[flag], delay[flag], "x", color="k", ms=5)
    measured = np.array(old["phase"].to_pylist())
    state = np.array([np.nan if v is None else v for v in old["phase_connected"].to_pylist()])
    diff = np.angle(np.exp(1j * (measured - state)))
    rms, big = np.sqrt(np.nanmean(diff**2)), np.nanargmax(np.abs(diff))
    b.plot(h, np.clip(diff, -LIM, LIM), ".", color=colour, ms=4, label=f"{name}: rms {rms:.2f}, largest {diff[big]:+.2f} rad")
    if abs(diff[big]) > LIM:
        b.annotate(f"{diff[big]:+.2f} rad", (h[big], np.sign(diff[big]) * LIM), xytext=(8, 0),
                   textcoords="offset points", va="center", color=colour)
a.plot([], [], "x", color="k", label="frifit's flag: the lowest tenth, always")
a.set_ylim(top=a.get_ylim()[1] + 1.2)
a.set_ylabel("residual delay [ns]")
a.legend(frameon=False, ncol=3, loc="upper left")
a.set_title("GR035, Torun-Svetloe, 2013-12-28: fringes of Mars Express and its calibrator", loc="left")
b.axhline(0, color="0.6", lw=0.6)
b.set_ylabel("measured - frifit [rad]")
b.set_xlabel("UTC [h] on 2013-12-28")
b.set_ylim(-LIM * 1.08, LIM * 1.08)
b.legend(frameon=False, loc="upper right", ncol=2, title="frifit reported the Kalman filter's state as the phase")
fig.savefig(out, metadata={"Date": None})
print(out)
