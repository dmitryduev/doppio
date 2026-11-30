#!/usr/bin/env python3
"""Oracle for doppio-data's .Z inflation (lzw_z through Store::fetch): the system `gzip -dc`,
an independent LZW decoder, applied to the real IONEX files in tests/data.

Run:  .venv/bin/python -I tools/oracle/data_inflate.py
Output: crates/doppio-data/tests/fixtures/inflate.json  ({file: {size, sha256 of the inflated bytes,
compressed_sha256}})
"""
import hashlib, json, os, subprocess

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
TESTS = os.path.join(ROOT, "crates/doppio-data/tests")


def main():
    out = {"_generator": "tools/oracle/data_inflate.py",
           "_gzip": subprocess.run(["gzip", "--version"], capture_output=True, text=True).stdout.strip()
                    or subprocess.run(["gzip", "--version"], capture_output=True, text=True).stderr.strip()}
    for name in ["CODG3620.13I.Z", "igsg3620.13i.Z"]:
        raw = open(os.path.join(TESTS, "data", name), "rb").read()
        plain = subprocess.run(["gzip", "-dc"], input=raw, capture_output=True, check=True).stdout
        out[name] = {"size": len(plain), "sha256": hashlib.sha256(plain).hexdigest(),
                     "compressed_sha256": hashlib.sha256(raw).hexdigest()}
        print(name, len(raw), "->", len(plain))
    path = os.path.join(TESTS, "fixtures/inflate.json")
    json.dump(out, open(path, "w"), indent=1)
    print("wrote", path)


if __name__ == "__main__":
    main()
