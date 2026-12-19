"""Check one-way vacuum Doppler against CSPICE on a synthetic 8.4 GHz downlink.

Window and stations from https://doi.org/10.5194/angeo-44-1501-2026, section 2.3.
Sample every minute, including both endpoints. No measured tones or scan times.

With the checkout's vlbi wheel, numpy and spiceypy installed, run from a new directory
and give the script that directory as its only argument. For the kernel downloads use

    naif=https://naif.jpl.nasa.gov/pub/naif/generic_kernels
    curl -fLO "$naif/lsk/naif0012.tls"
    curl -fLO "$naif/pck/gm_de440.tpc"
    curl -fLO "$naif/pck/earth_620120_260806.bpc"
    curl -fLO "$naif/spk/planets/de432s.bsp"
    curl -fLO "$naif/spk/planets/de440s.bsp"
    curl -fLO https://spiftp.esac.esa.int/data/SPICE/JUICE/kernels/spk/juice_orbc_000101_230414_310721_v01.bsp
    doppio data fetch core
    python /path/to/tools/oracle/juice_doppler.py .

The check runs offline, verifies kernel digests and records the EOP and leap tables.
All SPICE states are geometric except for the converged reception solution (CN).
"""

import argparse
import hashlib
import json
from datetime import datetime, timedelta
from pathlib import Path

import doppio
import numpy as np
import spiceypy as sp
from numpy.linalg import norm

ORBIT = "juice_orbc_000101_230414_310721_v01.bsp"
PINS = {
    ORBIT: "6fd0320cecd0f60d54464cf6b0469657b8857ac08fd188817b96efef573d465b",
    "naif0012.tls": "678e32bdb5a744117a467cd9601cd6b373f0e9bc9bbde1371d5eee39600a039b",
    "gm_de440.tpc": "924ddf4fb9ead9fe8a1aa55780bcabde40b09d00065d58226e24b68d8092f140",
    "earth_620120_260806.bpc": "652b02c0b3a5a283d393497f7f96e1fe4aa47ee6dcc035a089eb9e6b5df86643",
    "de432s.bsp": "363f32e14f5255359ac32c4d38080cf28ab55564a5e16696a75f63394b666e9b",
    "de440s.bsp": "c1c7feeab882263fc493a9d5a5b2ddd71b54826cdf65d8d17a76126b260a49f2",
}
# ITRF2020-u2024 positions in km propagated to MJD 60525 using the bundled
# VLBI SSC. Treat them as fixed in NAIF's ITRF93 for the independent check.
SITES = {
    "HOBART12": np.array([-3949.9912314, 2522.4212978, -4311.7075540]),
    "KATH12M": np.array([-4147.3550675, 4581.5422382, -1573.3025613]),
    "YARRA12M": np.array([-2388.8966797, 5043.3500862, -3078.5902695]),
}
C, F = 299792.458, 8.4e9  # km/s, Hz
L_B, L_C = 1.550519768e-8, 1.48082686741e-8
TIMES = [(datetime(2024, 8, 3, 19) + timedelta(minutes=i)).isoformat() for i in range(151)]


def state(body, t):
    return sp.spkssb(body, t, "J2000")


def link(t, xyz):
    return sp.spkcpo("-28", t, "J2000", "OBSERVER", "CN", xyz, "EARTH", "ITRF93")


def shapiro(t, xyz, gm):
    """Moyer 8-55 in seconds, with the gravitating body at each endpoint's epoch."""
    ray, light = link(t, xyz)
    tx = state(-28, t - light)[:3]
    rx = tx - ray[:3]
    total = 0.0
    for body, mu in gm.items():
        a = tx - state(body, t - light)[:3]
        b = rx - state(body, t)[:3]
        rho = norm(a - b)
        r = norm(a) + norm(b) + (2 * mu / C**2 if body == 10 else 0)
        total += 2 * mu / C**3 * np.log((r + rho) / (r - rho))
    return total


def oracle(t, xyz, gm):
    """Receive frequency minus F. Keep only first post-Newtonian clock and gravity terms."""

    def energy(x, epoch, omit=None):
        return x[3:] @ x[3:] / 2 + sum(
            mu / norm(x[:3] - state(body, epoch)[:3]) for body, mu in gm.items() if body != omit
        )

    ray, light = link(t, xyz)
    geometric = -F * (ray[:3] @ ray[3:]) / (C * norm(ray[:3]))
    tx = state(-28, t - light)
    earth = state(399, t)
    site = sp.sxform("ITRF93", "J2000", t) @ np.r_[xyz, 0.0, 0.0, 0.0]
    accel = (state(399, t + 60)[3:] - state(399, t - 60)[3:]) / 120
    # Proper time of the emitter and TT at the station, both relative to TDB.
    emit = L_B - energy(tx, t - light) / C**2
    simult = accel @ site[:3] + earth[3:] @ site[3:]
    recv = L_C - (energy(earth, t, omit=399) + simult) / C**2
    # Differentiate the path numerically, independently of Doppio's analytic rates.
    gravity = (shapiro(t + 2, xyz, gm) - shapiro(t - 2, xyz, gm)) / 4
    return geometric + (F + geometric) * (emit - recv) - F * gravity


def setup(folder, planet):
    cfg = {
        "data": {"offline": True},
        "ephemeris": {"planets": str(folder / planet)},
        "spacecraft": [{"name": "JUICE", "id": -28, "kernels": [str(folder / ORBIT)]}],
        "stations": {"solid_tide": False, "pole_tide": False, "ocean_loading": False},
        "media": {"troposphere": "off", "ionosphere": "off"},
    }
    ctx = doppio.Context(cfg, start=TIMES[0], stop=TIMES[-1])
    kernels = [str(folder / f) for f in PINS if f == planet or not f.startswith("de")]
    files = {Path(f["path"]).name: f["sha256"] for f in ctx.provenance()["files"]}
    for name in (planet, ORBIT):
        if files.get(name) != PINS[name]:
            raise ValueError(f"Doppio did not load the pinned {name}")
    return ctx, kernels, files


def compute(folder, planet):
    ctx, kernels, files = setup(folder, planet)
    product = [[ctx.doppler(name, "JUICE", utc, frequency=F).vacuum - F for name in SITES] for utc in TIMES]
    with sp.KernelPool(kernels):
        gm = {i: sp.bodvcd(i, "GM", 1)[1][0] for i in (10, 1, 2, 399, 301, 4, 5, 6, 7, 8, 9)}
        check = [[oracle(sp.str2et(utc), xyz, gm) for xyz in SITES.values()] for utc in TIMES]
    return np.array(product), np.array(check), files


def verify(folder):
    for name, expected in PINS.items():
        with (folder / name).open("rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() != expected:
                raise ValueError(f"SHA-256 mismatch for {name}")


def compare(a, b, tolerance):
    if a.shape != (len(TIMES), len(SITES)) or a.shape != b.shape:
        raise ValueError("incomplete Doppler grid")
    residual = a - b
    worst = np.max(np.abs(residual))
    if not np.isfinite(worst) or worst > tolerance:
        raise ValueError(f"max Doppler difference {worst} Hz exceeds {tolerance} Hz")
    return {"max_abs_hz": worst, "rms_hz": np.sqrt(np.mean(residual**2))}


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("kernels", type=Path)
    folder = parser.parse_args().kernels.resolve()
    verify(folder)
    report = {
        "doppio": doppio.__version__,
        "spice": sp.tkvrsn("TOOLKIT"),
        "spiceypy": sp.__version__,
        "numpy": np.__version__,
        "sha256": PINS.copy(),
        "samples_per_model": len(TIMES) * len(SITES),
    }
    a, x, files = compute(folder, "de432s.bsp")
    report["sha256"].update(files)
    b, y, files = compute(folder, "de440s.bsp")
    report["sha256"].update(files)
    # The terrestrial frames differ and we omit higher-order BCRS station terms.
    # Most of this cancels in the signed DE440s minus DE432s change.
    report["de432s"] = compare(a, x, 1e-3)
    report["de440s"] = compare(b, y, 1e-3)
    report["delta_error"] = compare(b - a, y - x, 5e-5)
    report["max_abs_model_shift_hz"] = np.max(np.abs(b - a))
    if report["max_abs_model_shift_hz"] < 1e-3:
        raise ValueError("missing DE432s to DE440s signal, check kernel selection")
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
