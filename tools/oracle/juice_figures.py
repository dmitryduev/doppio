"""Digitize JUICE PRIDE carrier and residual plots, using only NumPy.

Adapted from Figs. 6 and 12 of Molera Calvés et al. (2026), Ann. Geophys.
44, 1501–1518, https://doi.org/10.5194/angeo-44-1501-2026, © authors,
CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/). Retain attribution
and identify changes when sharing derived measurements. This adaptation
reads vector marker centres, clips to the plot and converts axes to s and Hz.
It also tests relative timing by correlating the published residuals.
"""

import hashlib
import re
import zlib
from collections import defaultdict
from itertools import combinations
from pathlib import Path

import numpy as np

SOURCE = "https://angeo.copernicus.org/articles/44/1501/2026/angeo-44-1501-2026-f{:02d}-high-res.pdf"
_SHA256 = {
    6: "2bddd5d8a54b2a0ea7ffaa82a4b0ccbee3d7ba5fd07a2704120d725846df2cbc",
    12: "8efb81fc1605dde403dbf5d55f219db04a6469897b53ed195c41f1ebf67a1d04",
}
# RGB values keyed to station labels in the two legends.
_STATION = {
    b"0 0 1": "Hb",
    b"1 0 0": "Ke",
    b"0 .502 0": "Yg",
    b"1 .6471 0": "Cd",
    b"1 .4118 .7059": "Hh",
}


def _content(folder: str | Path, figure: int) -> bytes:
    """Read the PDF plotting commands. Only the pinned files are supported."""
    if figure not in _SHA256:
        raise ValueError("Expected figure 6 or 12")
    path = Path(folder) / f"figure{figure:02d}.pdf"
    pdf = path.read_bytes()
    if hashlib.sha256(pdf).hexdigest() != _SHA256[figure]:
        raise ValueError(f"SHA-256 mismatch for {path}. Obtain {SOURCE.format(figure)}")

    # Both PDFs place page content in the first FlateDecode stream. Retain only
    # transforms, colours and clipping rectangles while expanding the circles.
    data = pdf.split(b">> stream\n", 1)[1]
    decoder = zlib.decompressobj()
    tail = b""
    lines = []
    for i in range(0, len(data), 8192):
        block = tail + decoder.decompress(data[i : i + 8192])
        body, _, tail = block.rpartition(b"\n")
        lines.extend(line for line in body.splitlines() if line.endswith((b" cm", b" rg", b" re")))
        if decoder.eof:
            break
    return b"\n".join(lines)


def read_figure(folder: str | Path, figure: int):
    """Read local figure06.pdf (14 Aug 2024) or figure12.pdf (20 Aug 2024).

    Obtain the original PDF from SOURCE.format(figure). Returns two dictionaries. First, station codes
    mapped to (UTC seconds since midnight, topocentric Hz), in plot order.
    Time and frequency grid steps are about 0.239 s and 0.622 Hz for figure 6,
    0.079 s and 0.533 Hz for figure 12. The plots cannot establish exact
    integration epochs. The second maps sites to the step second, post-step seconds
    and inverted marker heights for lag_check. Missing seconds stay missing.
    """

    content = _content(folder, figure)
    # Fit the upper panel's grid and tick transforms to its printed labels.
    x = re.findall(rb"^9\.375 0 0 9\.375 ([\d.]+) 0 cm\n1 1 1 RG", content, re.MULTILINE)
    y = re.findall(rb"^3\.125 0 0 3\.125 0 ([\d.]+) cm\n\.1647 ", content, re.MULTILINE)
    if figure == 6:
        utc_ticks = np.arange(15, 21) * 3600
        hz_ticks = np.arange(8436110000, 8436150000, 5000)
    else:
        utc_ticks = 63000 + np.arange(8) * 900
        hz_ticks = np.arange(8436165000, 8436200000, 5000)
    time = np.polyfit(np.array(x[: len(utc_ticks)], float), utc_ticks, 1)
    hz = np.polyfit(np.array(y[: len(hz_ticks)], float), hz_ticks, 1)

    def markers(clip, top, bottom):
        section = content.split(clip)[1].split(b"0 0 11250 9375 re")[0]
        points = defaultdict(list)
        marker = rb"^9\.375 0 0 9\.375 ([\d.]+) ([\d.]+) cm\n([\d. ]+) RG "
        for px, py, rgb in re.findall(marker, section, re.MULTILINE):
            if 1106.25 <= float(px) <= 10500 and top <= float(py) <= bottom:
                points[_STATION[rgb]].append((float(px), float(py)))
        return points

    upper = markers(b"1106.25 937.5 9393.75 5273.625 re\n", 937.5, 6211.125)
    result = {}
    for station, samples in upper.items():
        xs, ys = np.asarray(samples).T
        result[station] = np.polyval(time, xs), np.polyval(hz, ys)

    # Pearson correlation is unchanged by an affine conversion to Hz.
    lower = markers(b"1106.25 6364.875 9393.75 2260.125 re\n", 6364.875, 8625)
    series = {}
    for station, samples in lower.items():
        t, freq = result[station]
        step = int(t[np.argmax(abs(np.diff(freq))) + 1])
        xs, ys = np.asarray(samples).T
        sec = np.floor(np.polyval(time, xs)).astype(int)
        if np.any(np.diff(sec) <= 0):
            raise ValueError(f"Ambiguous plotted epochs for {station}")
        # Use only the post-step segment. Trim 20 s from both ends.
        keep = (sec >= step + 20) & (sec < int(t[-1]) - 20)
        series[station] = step, sec[keep], -ys[keep]
    return result, series


def lag_check(series) -> list[dict]:
    """Check the upper-panel step against Pearson correlations of the lower panel.

    Lag is the second station's plotted UTC second minus the first's for the
    same feature. Search ±17 integer seconds using only matched post-step
    residuals, with a 20 s guard at each end. Missing seconds stay missing.
    Each record gives the step lag, peak lag, zero and peak correlations,
    their difference and the pair counts. These describe the plots alone.
    """
    rows = []
    for first, second in combinations(series, 2):
        step_a, ta, a = series[first]
        step_b, tb, b = series[second]
        scores = {}
        for lag in range(-17, 18):
            _, i, j = np.intersect1d(ta + lag, tb, assume_unique=True, return_indices=True)
            if len(i) < 20:
                raise ValueError(f"Too little overlap for {first} and {second}")
            scores[lag] = float(np.corrcoef(a[i], b[j])[0, 1]), len(i)
        peak = max(scores, key=lambda lag: scores[lag][0])
        r0, n0 = scores[0]
        r, n = scores[peak]
        rows.append(
            {
                "first": first,
                "second": second,
                "step_lag_s": step_b - step_a,
                "lag_s": peak,
                "r_zero": r0,
                "r_peak": r,
                "delta_r": r - r0,
                "n": n,
                "n_zero": n0,
            }
        )
    return rows
