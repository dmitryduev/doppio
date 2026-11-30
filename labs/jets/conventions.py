"""Check of the Fourier conventions, independent of the imaging code.

The CLEAN-component table shipped with a MOJAVE map (flux, east offset, north offset) is turned
into model visibilities under the four possible parities and compared with the visibilities in
the .uvf of the same epoch. Only one parity can fit a one-sided jet.
Usage: python -I conventions.py [epoch ...]
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import jets


def main():
    for ep in sys.argv[1:] or ["2006_04_05"]:
        d = jets.read_uvfits(f"{jets.DATA}/2200+420.u.{ep}.uvf")
        c = jets.read_clean(f"{jets.DATA}/2200+420.u.{ep}.icn.fits.gz")
        f, x, y = c["cc"][0], c["cc"][1] * jets.MAS, c["cc"][2] * jets.MAS
        print(f"{ep}: {len(d['vis'])} visibilities, {len(f)} CLEAN components, sum {f.sum():.3f} Jy, "
              f"flux-weighted centroid east {np.sum(f * c['cc'][1]) / f.sum():+.2f} mas, north {np.sum(f * c['cc'][2]) / f.sum():+.2f} mas")
        for name, sgn, sx in [("exp(+2pi i(ul+vm)), l east", 1, 1), ("exp(-2pi i(ul+vm)), l east  (= rotated 180 deg)", -1, 1),
                              ("exp(+2pi i(ul+vm)), l west  (= mirrored east-west)", 1, -1), ("exp(-2pi i(ul+vm)), l west  (= mirrored north-south)", -1, -1)]:
            chi = 0.0
            for s in range(0, len(d["u"]), 4000):
                u, v = d["u"][s:s + 4000, None], d["v"][s:s + 4000, None]
                mod = (f[None] * np.exp(sgn * 2j * np.pi * (u * sx * x[None] + v * y[None]))).sum(1)
                chi += (d["w"][s:s + 4000] * np.abs(d["vis"][s:s + 4000] - mod) ** 2).sum()
            print(f"   {name:55s} chi2/(2K) = {chi / (2 * len(d['u'])):10.2f}   (weights as stored)")


if __name__ == "__main__":
    main()
