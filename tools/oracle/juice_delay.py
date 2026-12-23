"""Check JUICE geometric delay on the 3 August 2024 PRIDE baselines.

Window and sites from Molera Calvés et al. (2026), section 2.3,
https://doi.org/10.5194/angeo-44-1501-2026. The minute grid samples the
whole interval, including times when antennas could be on a calibrator.
Follow juice_doppler.py for setup, then run python juice_delay.py KERNEL_DIR.

For one wavefront received at the geocenter at UTC t, compare the differences
of station arrival times with Doppio's geometric delays. Independent CSPICE
CN reception uses linear station motion and first-order TT simultaneity.
It omits gravity and higher-order relativistic terms and treats the fixed
ITRF2020 sites as ITRF93. The 1 ns and 1 mHz guards allow for these approximations.

Separately, project both CN and CN+S geocentric rays onto the rotating array
to illustrate the scale of omitting annual aberration. This projection is
only a sensitivity test. Never add it to the barycentric delay. All Hz values
are +F times the derivative of a baseline delay at a synthetic 8.4 GHz.
These model comparisons use no observed visibilities or Doppler measurements.
"""

import argparse
import json
from itertools import combinations
from pathlib import Path

import doppio
import juice_doppler as jd
import numpy as np
import spiceypy as sp
from numpy.linalg import norm


def arrival(ray, x, v):
    """Station minus geocenter in seconds for one emission event, in km and km/s."""
    tau = np.zeros(len(x))
    for _ in range(3):
        y = x + tau[:, None] * v
        # Rationalize |ray - y| - |ray| to avoid subtracting two large ranges.
        tau = np.sum(y * (y - 2 * ray), axis=1) / (norm(ray - y, axis=1) + norm(ray)) / jd.C
    return tau


def reference(et):
    rot = sp.sxform("ITRF93", "J2000", et)
    xyz = np.array(list(jd.SITES.values()))
    x, v = xyz @ rot[:3, :3].T, xyz @ rot[3:, :3].T
    earth_v = jd.state(399, et)[3:]
    ray = sp.spkpos("-28", et, "J2000", "CN", "399")[0]
    apparent = sp.spkpos("-28", et, "J2000", "CN+S", "399")[0]
    tt = arrival(ray, x, v + earth_v) - x @ earth_v / jd.C**2
    signature = arrival(ray, x, v) - arrival(apparent, x, v)
    return tt, signature, np.degrees(sp.vsep(ray, apparent)) * 3600


def summarize(residual, signature):
    """Convert signed baseline differences to ns and Hz on the one-minute grid."""
    values = np.array([residual, signature])
    if values.shape != (2, len(jd.TIMES)) or not np.isfinite(values).all():
        raise ValueError("incomplete or nonfinite baseline series")
    ns, effect_ns = values * 1e9
    hz, effect_hz = np.gradient(values, 60, axis=1, edge_order=2) * jd.F
    delay, rate = np.max(np.abs(ns)), np.max(np.abs(hz))
    if delay > 1 or rate > 1e-3:
        raise ValueError(f"geometric delay comparison failed at {delay} ns or {rate} Hz")
    return {
        "max_abs_error_ns": delay,
        "max_abs_error_hz": rate,
        "cn_minus_cn_s_ns_min_max": [min(effect_ns), max(effect_ns)],
        "cn_minus_cn_s_hz_min_max": [min(effect_hz), max(effect_hz)],
    }


def compute(folder):
    jd.verify(folder)
    ctx, kernels, files = jd.setup(folder, "de432s.bsp")
    model = np.array(
        [[ctx.delay(doppio.GEOCENTER, site, "JUICE", t).geometric for site in jd.SITES] for t in jd.TIMES]
    )
    with sp.KernelPool(kernels):
        control, effect, angles = zip(*(reference(sp.str2et(t)) for t in jd.TIMES))
    if not all(18 < angle < 19 for angle in angles):
        raise ValueError("unexpected geocentric CN to CN+S angle")
    error = model - np.array(control)
    effect = np.array(effect)
    baselines = {}
    for (i, a), (j, b) in combinations(enumerate(jd.SITES), 2):
        baselines[f"{b}-{a}"] = summarize(error[:, j] - error[:, i], effect[:, j] - effect[:, i])
    return {
        "doppio": doppio.__version__,
        "spice": sp.tkvrsn("TOOLKIT"),
        "sha256": {Path(k).name: jd.PINS[Path(k).name] for k in kernels} | files,
        "utc": [jd.TIMES[0], jd.TIMES[-1]],
        "samples_per_baseline": len(jd.TIMES),
        "frequency_hz": jd.F,
        "cn_to_cn_s_arcsec_min_max": [min(angles), max(angles)],
        "baselines": baselines,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("kernels", type=Path)
    print(json.dumps(compute(parser.parse_args().kernels.resolve()), indent=2, allow_nan=False))
