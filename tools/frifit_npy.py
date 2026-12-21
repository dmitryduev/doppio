#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy>=1.24"]
# ///
"""Convert frifit's pickled spectra files (`T6Zc.MEX.sub5.npy`: a Python 2 pickle of a dict with
`time`, `weight`, `data`) into the plain-NumPy directories `doppio fringe` reads:
`<name>/time.npy` (UTC MJD, <f8), `weight.npy` (<f4) and `data.npy` (<c8, time x channels), first
polarization only.

Unpickling runs code from the file: convert only files you or your correlator wrote.

    tools/frifit_npy.py exp/gr035/debug/noion/*.npy -o spectra/
"""

import argparse
import pathlib

import numpy as np


def convert(src: pathlib.Path, out: pathlib.Path) -> pathlib.Path:
    d = np.load(src, allow_pickle=True, encoding="latin1").item()
    data, weight = np.asarray(d["data"]), np.asarray(d["weight"])
    if data.ndim == 3:
        data = data[:, :, 0]
    if weight.ndim == 2:
        weight = weight[:, 0]
    dst = out / src.stem
    dst.mkdir(parents=True, exist_ok=True)
    np.save(dst / "time.npy", np.ascontiguousarray(d["time"], dtype="<f8"))
    np.save(dst / "weight.npy", np.ascontiguousarray(weight, dtype="<f4"))
    np.save(dst / "data.npy", np.ascontiguousarray(data, dtype="<c8"))
    return dst


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("files", nargs="+", type=pathlib.Path)
    p.add_argument("-o", "--out", type=pathlib.Path, default=pathlib.Path("."))
    a = p.parse_args()
    stems = [f.stem for f in a.files]
    if len(set(stems)) != len(stems):
        p.error("two files of the same name would go into one directory: convert them into different -o")
    for f in a.files:
        print(convert(f, a.out))


if __name__ == "__main__":
    main()
