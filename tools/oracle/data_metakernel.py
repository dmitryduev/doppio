#!/usr/bin/env python3
"""Oracle for doppio-data's meta-kernel parser (src/metakernel.rs): SPICE's own text-kernel
reader. `ldpool` loads the variables of a meta-kernel into the kernel pool without loading the
kernels it lists; the lists are then read back with `gcpool`/`stpool`.

Run:  .venv/bin/python -I tools/oracle/data_metakernel.py
Output: crates/doppio-data/tests/fixtures/metakernel.json
"""
import json, os
import spiceypy as sp

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
TESTS = os.path.join(ROOT, "crates/doppio-data/tests")


def pool_strings(name):
    n, _ = sp.dtpool(name)
    out = []
    for start in range(0, n, 100):
        out.extend(sp.gcpool(name, start, 100, 512))
    return out


def main():
    out = {"_generator": "tools/oracle/data_metakernel.py", "_spice": sp.tkvrsn("TOOLKIT")}
    for name in ["VEX_OPS.TM", "MEX_OPS.TM", "juice_ops.tm"]:
        sp.kclear()
        sp.ldpool(os.path.join(TESTS, "data", name))
        symbols, values = pool_strings("PATH_SYMBOLS"), pool_strings("PATH_VALUES")
        kernels = pool_strings("KERNELS_TO_LOAD")
        for sym, val in zip(symbols, values):
            kernels = [k.replace("$" + sym, val) for k in kernels]
        out[name] = {
            "kernels": kernels,
            "id": pool_strings("MK_IDENTIFIER")[0],
            "skd_version": pool_strings("SKD_VERSION")[0],
        }
        print(name, len(kernels), "kernels", out[name]["id"])
    path = os.path.join(TESTS, "fixtures/metakernel.json")
    json.dump(out, open(path, "w"), indent=None, separators=(",", ":"))
    print("wrote", path, os.path.getsize(path), "bytes")


if __name__ == "__main__":
    main()
