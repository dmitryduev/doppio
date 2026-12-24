"""The figure of `doppio phaseref --combine` in docs/USE-CASES.md, from the simulated run on a
calibrator too weak for one band in one hand.

    cargo run --release -p doppio --example weak -- weak.fits
    .venv/bin/python tools/combine_figure.py weak.fits docs/verification/combine.png

Needs the doppio extension (crates/doppio-py: maturin develop), numpy and matplotlib.
"""

import sys

import matplotlib

matplotlib.use("agg")
import matplotlib.pyplot as plt
import numpy as np

import doppio

file, out = sys.argv[1:3]
SERIES = ["#257de0", "#f47230"]  # categorical slots, in their fixed order: BB, CC
INK, QUIET, GRID = "#191919", "#666666", "#e6e6e6"
names = dict(calibrator="CAL", target="TARGET", check="CHECK")
STATIONS = ["BB", "CC"]
MODES = [("one band,\none hand", 1), ("RR and LL\nof a band", 2), ("4 bands,\none hand", 4), ("4 bands,\nRR and LL", 8)]
runs = {
    1: [doppio.phaseref(file, **names, polarization=hand) for hand in ("RR", "LL")],
    2: [doppio.phaseref(file, **names, combine="hands")],
    4: [doppio.phaseref(file, **names, combine="bands", polarization=hand) for hand in ("RR", "LL")],
    8: [doppio.phaseref(file, **names, combine="all")],
}


def rows(run, station):
    return [s for s in run.solutions["solutions"] if s["station"] == station]


plt.rcParams.update({"font.size": 9, "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": QUIET})
plt.rcParams.update({"xtick.color": QUIET, "ytick.color": QUIET, "axes.titlesize": 9.5})
fig, (left, middle, right) = plt.subplots(1, 3, figsize=(11.5, 3.9), constrained_layout=True)

# the weak station in every calibrator scan: each band and hand alone, and all of them together
start = min(s["seconds"] for s in rows(runs[8][0], "CC"))
alone = [s for run in runs[1] for s in rows(run, "CC") if s.get("detection") is not None]
for solved, face in ((False, "white"), (True, SERIES[1])):
    some = [s for s in alone if (s["status"] == "solved") == solved]
    minutes = np.array([s["seconds"] - start for s in some]) / 60
    left.plot(minutes, [s["detection"] for s in some], ls="none", marker="o", ms=4.5, mfc=face, mec=SERIES[1], mew=0.9, alpha=0.8)
together = rows(runs[8][0], "CC")
minutes = np.array([s["seconds"] - start for s in together]) / 60
assert all(s["status"] == "solved" for s in together)
left.plot(minutes, [s["detection"] for s in together], lw=2, marker="o", ms=6, color=SERIES[1], mec="white", mew=1)
found = sum(s["status"] == "solved" for s in alone)
left.annotate(f"all 8 together: solved in {len(together)} of {len(together)} scans", (minutes[5], min(s["detection"] for s in together)), xytext=(0, -14), textcoords="offset points", ha="center")
left.annotate(
    f"each band and hand alone:\nsolved in {found} of {len(alone)} (hollow: no solution)",
    (minutes[5], max(s["detection"] for s in alone)),
    xytext=(0, 6),
    textcoords="offset points",
    ha="center",
)
left.set(xlabel="minutes", ylabel="detection of station CC [sigma]", ylim=(0, None))
left.set_title("the weak station is found in every calibrator scan", loc="left")
print("CC alone: solved", found, "of", len(alone), "; together", [round(s["detection"], 1) for s in together])

# the error of a station phase against how much is fitted together
for color, station in zip(SERIES, STATIONS):
    points = []
    for _, n in MODES:
        sigmas = [s["phase_sigma_deg"] for run in runs[n] for s in rows(run, station) if s["status"] == "solved"]
        share = len(sigmas) / sum(len(rows(run, station)) for run in runs[n])
        if share > 0.5:
            points.append((n, np.median(sigmas)))
    x, y = np.array(points).T
    middle.plot(x, y, ls="none", marker="o", ms=7, color=color, mec="white", mew=1, zorder=3)
    # the law: the error of the first point over the square root of what is added
    law = np.array([1, 2, 4, 8])
    middle.plot(law[law >= x[0]], y[0] * np.sqrt(x[0] / law[law >= x[0]]), color=color, lw=1.2, alpha=0.6)
    middle.annotate(station, (x[-1], y[-1]), xytext=(9, 0), textcoords="offset points", va="center")
    print(station, [(int(a), round(float(b), 2)) for a, b in points])
middle.set(xscale="log", yscale="log", xlabel="bands x hands in one fit", ylabel="median error of a station phase [deg]")
middle.set_xticks([1, 2, 4, 8], ["1", "2", "4", "8"])
middle.set_yticks([2, 3, 4, 6], ["2", "3", "4", "6"])
middle.minorticks_off()
middle.margins(x=0.12, y=0.15)
middle.set_title("errors fall as 1 / sqrt(bands x hands): the lines", loc="left")

# what of the target is calibrated: the gaps that two scans bridge by themselves (a gap that they
# leave open has a "whole_run" entry), and those that the whole run decides
width = 0.36
for k, (color, station) in enumerate(zip(SERIES, STATIONS)):
    two, whole = [], []
    for _, n in MODES:
        gaps = [g for run in runs[n] for g in run.solutions["gaps"] if g["station"] == station]
        total = 10 * sum(len(run.solutions["bands"]) for run in runs[n])
        bridged = [g for g in gaps if g["link"] == "connected"]
        two.append(100 * sum("whole_run" not in g for g in bridged) / total)
        whole.append(100 * len(bridged) / total)
    at = np.arange(len(MODES)) + (k - 0.5) * (width + 0.03)
    right.bar(at, whole, width, color=color, alpha=0.35)
    right.bar(at, two, width, color=color)
    for x, low, high in zip(at, two, whole):
        right.annotate(f"{high:.0f}", (x, high), xytext=(0, 2), textcoords="offset points", ha="center", fontsize=8)
        if 8 < low < high - 8:
            right.annotate(f"{low:.0f}", (x, low), xytext=(0, -10), textcoords="offset points", ha="center", fontsize=8, color="white")
    right.annotate(station, (at[-1], whole[-1]), xytext=(0, 13), textcoords="offset points", ha="center")
    print(station, "gaps bridged [%]: by two scans", [round(s) for s in two], "with the whole run", [round(s) for s in whole])
right.set_xticks(range(len(MODES)), [m[0] for m in MODES], fontsize=8)
right.set(ylabel="gaps between calibrator scans bridged [%]", ylim=(0, 118))
right.set_yticks([0, 25, 50, 75, 100])
right.set_title("bridged by two scans (solid), the run (pale)", loc="left")

for axis in (left, middle, right):
    axis.grid(color=GRID, lw=0.6, axis="y")
    axis.set_axisbelow(True)
    axis.spines[["top", "right"]].set_visible(False)
fig.suptitle(
    "simulated: three 12 m stations, 4 bands of 32 MHz at 8.4 GHz in RR and LL, calibrator scans of 60 s every 300 s",
    x=0.01,
    ha="left",
    fontsize=9,
    color=QUIET,
)
fig.savefig(out, dpi=150)
