"""The phase-referencing figure of docs/USE-CASES.md, from two simulated runs: one with clock
errors only, one with a zenith delay left in the model of one station.

    cargo run --release -p doppio --example nodding -- nodding.fits
    cargo run --release -p doppio --example nodding -- wet.fits --zenith-delay-ps 200
    .venv/bin/python tools/phaseref_figure.py nodding.fits wet.fits docs/verification/phaseref.png

Needs the doppio extension (crates/doppio-py: maturin develop), numpy and matplotlib.
"""

import sys

import matplotlib

matplotlib.use("agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Ellipse

import doppio

clean_file, wet_file, out = sys.argv[1:4]
TRUTH = {"target": (0.8, -0.5), "check": (0.0, 0.0)}  # where the example puts them [mas]
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600"]  # categorical slots, in their fixed order
INK, QUIET, GRID = "#191919", "#666666", "#e6e6e6"
sources = dict(calibrator="CAL", target="TARGET", check="CHECK")
clean = doppio.phaseref(clean_file, **sources)
wet = doppio.phaseref(wet_file, **sources)

plt.rcParams.update({"font.size": 9, "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": QUIET})
plt.rcParams.update({"xtick.color": QUIET, "ytick.color": QUIET, "axes.titlesize": 9.5})
fig, (left, middle, right) = plt.subplots(1, 3, figsize=(11.5, 3.9), constrained_layout=True)

# the station delays the calibrator gives, against the reference station
table = clean.solutions
start = min(s["seconds"] for s in table["solutions"])
stations = [name for name in clean.stations if name != clean.reference]
for color, station in zip(SERIES, stations):
    rows = [s for s in table["solutions"] if s["station"] == station and s["band"] == 0 and s["status"] == "solved"]
    hours = np.array([s["seconds"] - start for s in rows]) / 3600
    delay = np.array([s["delay_ns"] for s in rows])
    left.plot(hours, delay, color=color, lw=2, marker="o", ms=3)
    left.annotate(station, (hours[-1], delay[-1]), xytext=(5, 0), textcoords="offset points", va="center")
left.set(xlabel="hours", ylabel=f"delay against {clean.reference} [ns]")
left.set_title(f"station delays on {clean.calibrator['name']}, one per scan", loc="left")
left.margins(x=0.08)
left.grid(color=GRID, lw=0.6)
left.spines[["top", "right"]].set_visible(False)

# the target, calibrated
image = clean.image(npix=256, cell_mas=0.1)
fit = clean.position(bootstrap=0)
edge = (image.npix / 2 + 0.5) * image.cell_mas
shown = middle.imshow(
    image.image,
    origin="lower",
    extent=[edge, edge - image.npix * image.cell_mas, -edge, image.npix * image.cell_mas - edge],
    cmap="Blues",
    vmin=0,
    vmax=image.peak,
)
middle.plot(*fit.offset_mas, marker="+", ms=12, mew=1.2, color=INK)
middle.set(xlim=(8, -8), ylim=(-8, 8), xlabel="east [mas]", ylabel="north [mas]")
east, north = fit.offset_mas
middle.set_title(f"dirty image of the target; fit {east:+.3f}, {north:+.3f} mas", loc="left")
fig.colorbar(shown, ax=middle, shrink=0.85, label="Jy/beam")

# where the fits land against where the sources are, with and without the troposphere error
runs = [("clocks only", clean, SERIES[0]), ("and 200 ps of zenith delay at MK", wet, SERIES[1])]
for label, run, color in runs:
    for source, marker in (("target", "o"), ("check", "s")):
        found = run.position(source, bootstrap=0)
        x, y = (1e3 * (found.offset_mas[k] - TRUTH[source][k]) for k in (0, 1))
        major, minor, pa = found.ellipse_mas
        # the position angle is from north through east; east is to the left
        right.add_patch(Ellipse((x, y), 2e3 * minor, 2e3 * major, angle=-pa, fc=color, alpha=0.25, ec="none"))
        right.plot(x, y, marker=marker, ms=7, color=color, mec="white", mew=1, ls="none")
        if run is wet:
            right.annotate(source, (x, y), xytext=(8, 6), textcoords="offset points")
handles = [plt.Line2D([], [], marker="o", ms=7, color=color, ls="none", label=label) for label, _, color in runs]
handles += [
    plt.Line2D([], [], marker=marker, ms=6, color=QUIET, ls="none", label=name)
    for name, marker in (("target", "o"), ("check source", "s"))
]
right.legend(handles=handles, loc="lower left", frameon=False, fontsize=8, handletextpad=0.2, borderaxespad=0.2)
right.axhline(0, color=GRID, lw=0.8, zorder=0)
right.axvline(0, color=GRID, lw=0.8, zorder=0)
right.set(xlim=(110, -110), ylim=(-110, 110), aspect="equal")
right.set(xlabel="east error [microarcsec]", ylabel="north error [microarcsec]")
right.set_title("fitted minus true position", loc="left")
right.spines[["top", "right"]].set_visible(False)

fig.suptitle(
    "simulated: five stations nod for 3 h between a calibrator, a target 2 deg away and a check source",
    x=0.01,
    ha="left",
    fontsize=9,
    color=QUIET,
)
fig.savefig(out, dpi=150)
for label, run, _ in runs:
    for source in ("target", "check"):
        found = run.position(source, bootstrap=0)
        error = [1e3 * (found.offset_mas[k] - TRUTH[source][k]) for k in (0, 1)]
        sigma = [1e3 * x for x in found.sigma_mas]
        print(f"{label}: {source} {error[0]:+.1f} {error[1]:+.1f} microarcsec, sigma {sigma[0]:.1f} {sigma[1]:.1f}")
