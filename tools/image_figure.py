"""The imaging figure of docs/USE-CASES.md: dirty beam, dirty image and what is left of the image
once the fitted point source is taken out, for a calibrated UVFITS file.

    curl -O https://www.cv.nrao.edu/2cmVLBA/data/2200+420/2019_06_13/2200+420.u.2019_06_13.uvf
    .venv/bin/python tools/image_figure.py 2200+420.u.2019_06_13.uvf docs/verification/bllac_dirty.png

Needs the doppio extension (crates/doppio-py: maturin develop), numpy and matplotlib.
"""

import sys

import matplotlib

matplotlib.use("agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Ellipse

import doppio

file, out = sys.argv[1], sys.argv[2]
HALF = 12.0  # half the width of each panel [mas]
image = doppio.image(file, npix=1024, cell_mas=0.1)
fit = doppio.position(file, bootstrap=0)
n, cell = image.npix, image.cell_mas
edge = (n / 2 + 0.5) * cell
extent = [edge, edge - n * cell, -edge, n * cell - edge]  # east to the left, north up
major, minor, pa = image.restoring_beam
source = image.summary["input"]["source"]
# the offset of the fit is a twentieth of a pixel here: the beam is not shifted
rest = image.image - fit.flux * image.beam

plt.rcParams.update({"font.size": 9})
fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.9), constrained_layout=True, sharex=True, sharey=True)
panels = [
    (image.beam, "dirty beam", "RdBu_r", (-1, 1), ""),
    (image.image, f"dirty image, peak {image.peak:.3f} Jy/beam", "inferno", (-0.15 * image.peak, image.peak), "Jy/beam"),
    (rest, f"image - {fit.flux:.3f} Jy x beam", "RdBu_r", (-0.25, 0.25), "Jy/beam"),
]
for ax, (data, title, cmap, (lo, hi), unit) in zip(axes, panels):
    shown = ax.imshow(data, origin="lower", extent=extent, cmap=cmap, vmin=lo, vmax=hi, interpolation="nearest")
    fig.colorbar(shown, ax=ax, location="bottom", shrink=0.9, pad=0.02, label=unit)
    ax.set_title(title, loc="left")
    ax.set_xlim(HALF, -HALF)
    ax.set_ylim(-HALF, HALF)
    ax.set_xlabel("east [mas]")
    # the fitted beam at half maximum: its angle is from north through east, clockwise in (east, north)
    ax.add_patch(Ellipse((HALF - 2, -HALF + 2), minor, major, angle=-pa, fill=False, color="0.4", lw=1))
axes[0].set_ylabel("north [mas]")
fig.suptitle(
    f"{source}, 15 GHz, VLBA, 2019-06-13 (MOJAVE): natural weighting, beam {major:.2f} x {minor:.2f} mas at {pa:.0f} deg",
    x=0.01,
    ha="left",
)
fig.savefig(out, dpi=110, metadata={"Software": None})
print(out)
