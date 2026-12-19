"""Check station differences on two *digitized* JUICE passes in August 2024.

Use the kernel directory from juice_doppler.py. Save the two original journal
PDFs named in juice_figures.py as figure06.pdf and figure12.pdf there.
Run python juice_passes.py KERNEL_DIR. The two figures are from https://doi.org/10.5194/angeo-44-1501-2026.
The plot resolution and unknown transmitter preclude an absolute Doppler test.
"""

import argparse
import json
from itertools import combinations
from pathlib import Path

import doppio
import juice_doppler as jd
import numpy as np
from juice_figures import lag_check, read_figure

SITES = {"Hb": "HOBART12", "Ke": "KATH12M", "Yg": "YARRA12M", "Cd": "CEDUNA", "Hh": "HARTRAO"}
F = 8.436e9  # arbitrary scale for the one-way receive ratio
WINDOW = np.arange(-30, 31)


def select(t, f):
    # The markers form a one-second comb, quantized horizontally by the PDF.
    # Associate with the midpoints. Preserve gaps and never pair across the step.
    u = np.floor(t) + 0.5
    if not np.isfinite(f).all() or not np.all(np.diff(u) >= 1) or np.max(np.abs(u - t)) > 0.2:
        raise ValueError("expected finite 1 Hz samples on distinct half seconds")
    jumps = np.flatnonzero(np.abs(np.diff(f)) > 1000)
    if len(jumps) != 1 or u[jumps[0] + 1] - u[jumps[0]] != 1:
        raise ValueError("expected one large step between adjacent samples")
    step = u[jumps[0]] + 0.5
    contiguous = np.zeros(len(u), dtype=bool)
    contiguous[30:-30] = (u[60:] - u[:-60]) == 60
    return u, step, contiguous


def slope(f):
    """Linear regression on 61 consecutive seconds. Discard edge values in select."""
    return np.correlate(f - f[0], WINDOW, mode="same") / (WINDOW @ WINDOW)


def sample(ctx, mjd, site, t, f):
    u, step, keep = select(t, f)
    pred = ctx.dopplers(SITES[site], "JUICE", (np.full(len(u), mjd), u), frequency=F)
    ratio = pred["frequency"] / F
    source = f / ratio
    # For a plot tag error dt, the first-order error in f / ratio is (df/dt) dt / ratio.
    values = np.array([u, source, pred["downlink_light_time"], slope(source), slope(f) / ratio])
    # As a control, use only model slopes after the step. A constant
    # oscillator then needs no transport between emission times.
    fixed = np.array(
        [u, source, pred["downlink_light_time"], np.zeros_like(u), slope(pred["frequency"]) / ratio]
    )
    fixed[:, u <= step] = values[:, u <= step]
    if not np.all(np.isfinite(values)):
        raise ValueError(f"nonfinite prediction at {site}")
    return step, values[:, keep], fixed[:, keep]


def pair(x, y):
    t, i, k = np.intersect1d(x[0], y[0], assume_unique=True, return_indices=True)
    # Same receiving UTC, different emitting epochs. Transport each inferred
    # frequency to the mean emission time before differencing.
    correction = (x[2, i] - y[2, k]) * (x[3, i] + y[3, k]) / 2
    residual = x[1, i] - y[1, k] + correction
    return t, residual, x[4, i], y[4, k]


def solve(data):
    """Fit one time coefficient and a relative frequency intercept per site before the step."""
    sites = sorted(data)
    steps = [data[s][0] for s in sites]
    blocks = []
    for i, j in combinations(range(len(sites)), 2):
        t, b, a1, a2 = pair(data[sites[i]][1], data[sites[j]][1])
        # Column zero of the intercept block is the fixed reference, left out of the fit.
        design = np.zeros((len(t), 2 * len(sites)))
        design[:, i], design[:, j] = a1, -a2
        design[:, len(sites) + i], design[:, len(sites) + j] = 1, -1
        blocks.append(np.column_stack((t, b, np.delete(design, len(sites), axis=1))))
    rows = np.vstack(blocks)
    t, b, x = rows[:, 0], rows[:, 1], rows[:, 2:]
    train, test = t < min(steps) - 30, t > max(steps) + 30

    def fit(features, mask):
        params, _, rank, _ = np.linalg.lstsq(features[mask], b[mask], rcond=None)
        if rank != features.shape[1]:
            raise ValueError("underdetermined station fit")
        return params, b - features @ params

    def stats(mask, e, intercepts):
        if not mask.any():
            raise ValueError("empty evaluation interval")
        return {
            "pairs": int(mask.sum()),
            "distinct_seconds": int(np.unique(t[mask]).size),
            "raw_rms_hz": np.sqrt(np.mean(b[mask] ** 2)),
            "intercepts_only_rms_hz": np.sqrt(np.mean(intercepts[mask] ** 2)),
            "residual_rms_hz": np.sqrt(np.mean(e[mask] ** 2)),
        }

    # Use disjoint 61-second slope windows across each split. For the earlier
    # holdout, train again from scratch, stopping half an hour before the step.
    cut = min(steps) - 1800
    early = t < cut - 30
    offsets = x[:, len(sites) :]
    params, e = fit(x, train)
    _, intercepts = fit(offsets, train)
    _, early_e = fit(x, early)
    _, early_intercepts = fit(offsets, early)
    return {
        "step_seconds_utc": dict(zip(sites, steps)),
        "time_coefficient_s": dict(zip(sites, params[: len(sites)])),
        "intercept_hz": dict(zip(sites, [0.0, *params[len(sites) :]])),
        "fit": stats(train, e, intercepts),
        "held_out_before_step": stats(train & (t > cut + 30), early_e, early_intercepts),
        "held_out_after_step": stats(test, e, intercepts),
    }


def run(folder):
    jd.verify(folder)
    cfg = {
        "data": {"offline": True},
        "ephemeris": {"planets": str(folder / "de432s.bsp")},
        "spacecraft": [{"name": "JUICE", "id": -28, "kernels": [str(folder / jd.ORBIT)]}],
        "media": {"troposphere": "gpt3", "ionosphere": "off"},
    }
    ctx = doppio.Context(cfg, start="2024-08-14", stop="2024-08-21")
    files = {Path(f["path"]).name: f["sha256"] for f in ctx.provenance()["files"]}
    report = {"doppio": doppio.__version__, "sha256": files}
    for figure, mjd in [(6, 60536), (12, 60542)]:
        tracks, lower = read_figure(folder, figure)
        data = {s: sample(ctx, mjd, s, t, f) for s, (t, f) in tracks.items()}
        fixed = {s: (step, control) for s, (step, _, control) in data.items()}
        report[f"figure_{figure}"] = {
            "constant_oscillator_after_step": solve(fixed)["held_out_after_step"],
            "markers": {s: len(t) for s, (t, _) in tracks.items()},
            **solve(data),
            "lags": lag_check(lower),
        }
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("kernels", type=Path)
    print(json.dumps(run(parser.parse_args().kernels.resolve()), indent=2, allow_nan=False))
