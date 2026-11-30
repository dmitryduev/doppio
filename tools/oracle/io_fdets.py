"""Oracle for doppio-io `fdets` (PRIDE frequency detections).

numpy reads the numeric columns, astropy the time tags; the absolute sky frequency is formed in exact
decimal arithmetic (base 8412.00 MHz + detection) and then rounded once to a double.

Run:  .venv/bin/python -I tools/oracle/io_fdets.py   ->  crates/doppio-io/tests/fixtures/fdets.json
"""
import json
import math
from decimal import Decimal
from pathlib import Path

import numpy as np
from astropy.time import Time

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "crates" / "doppio-io" / "tests" / "data"
DL = ROOT / ".notes" / "downloads" / "gr035_fdets"
OUT = ROOT / "crates" / "doppio-io" / "tests" / "fixtures" / "fdets.json"

result = {}
for name in ("Fdets.mex2013.12.28.Ht.complete.r2i.txt", "Fdets.mex2013.12.28.Ur.complete.r2i.txt", "Fdets.mex2013.12.28.Ht.flyby.r2i.txt"):
    lines = (DATA / name).read_text().splitlines()
    header = [l for l in lines if l.startswith("#")]
    base_mhz = Decimal(header[1].split(":")[1].split()[0])
    values = np.loadtxt(DATA / name, usecols=(1, 2, 3, 4), comments="#")
    stamps = [l.split()[0] for l in lines if not l.startswith("#")]
    texts = [l.split()[3] for l in lines if not l.startswith("#")]
    times = Time(stamps, scale="utc")
    rows = []
    for stamp, t, text, v in zip(stamps, times, texts, values):
        h, m, s = stamp[11:].split(":")
        rows.append({
            "time": [int(math.floor(t.mjd)), int(h) * 3600 + int(m) * 60 + float(s)],
            "snr": v[0], "spectral_max": v[1], "freq_detection": v[2], "doppler_noise": v[3],
            "sky": float(base_mhz * 1000000 + Decimal(text)),
        })
    result[name] = {"station": header[0].split()[6], "date": header[0].split()[4], "base_freq": float(base_mhz * 1000000), "rows": rows}
    full = DL / name
    if full.exists():
        n = sum(1 for l in full.read_text().splitlines() if l and not l.startswith("#"))
        result[name]["full_file"] = {"detections": n, "last": full.read_text().splitlines()[-1].split()[0]}
OUT.write_text(json.dumps(result, separators=(",", ":")))
print(OUT, OUT.stat().st_size, "bytes")
for k, v in result.items():
    print(k, v["station"], v["date"], v["base_freq"], len(v["rows"]), v["rows"][0], v.get("full_file"))
