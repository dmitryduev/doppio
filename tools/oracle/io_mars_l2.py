"""Oracle for doppio-io `mars_l2` (MaRS level-2 closed-loop Doppler tables).

Independent reading by the fixed byte columns of the PDS label (START_BYTE / BYTES of the 17 COLUMN
objects; the Rust reader splits on blanks), astropy for the UTC calendar and for UTC -> TDB.

Run:  .venv/bin/python -I tools/oracle/io_mars_l2.py   ->  crates/doppio-io/tests/fixtures/mars_l2.json
"""
import json
import math
from pathlib import Path

from astropy.time import Time

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "crates" / "doppio-io" / "tests" / "data"
OUT = ROOT / "crates" / "doppio-io" / "tests" / "fixtures" / "mars_l2.json"

# (name, 1-based start byte, width) from m63odfxl02_dpx_133630348_00.lbl
COLUMNS = [
    ("sample", 1, 5), ("utc", 8, 23), ("doy", 33, 14), ("et", 49, 16), ("distance_km", 67, 15), ("tx_time", 84, 23),
    ("tx_freq", 109, 17), ("tx_rate", 128, 13), ("observed", 143, 17), ("predicted", 162, 17), ("atmosphere", 181, 9),
    ("residual", 192, 15), ("signal_level", 209, 6), ("diff_doppler", 217, 17),
]
FLAGS = {"tx_freq": -999999999.999999, "tx_rate": -99999.999999, "observed": -999999999.999999,
         "predicted": -999999999.999999, "atmosphere": -9.999999, "signal_level": -999.9, "diff_doppler": -999999999.999999}
J2000_TDB = Time("2000-01-01T12:00:00", scale="tdb")


def day_sec(iso):
    t = Time(iso, scale="utc")
    h, m, s = iso[11:].split(":")
    return [int(math.floor(t.mjd)), int(h) * 3600 + int(m) * 60 + float(s)]


def read(name):
    blob = (DATA / name).read_bytes()
    assert len(blob) % 268 == 0
    rows = []
    for i in range(0, len(blob), 268):
        rec = blob[i:i + 268].decode()
        row = {}
        for col, start, width in COLUMNS:
            text = rec[start - 1:start - 1 + width].strip()
            if col in ("utc", "tx_time"):
                row[col] = None if text.startswith("0000") else day_sec(text)
                row[col + "_text"] = text
            elif col == "sample":
                row[col] = int(text)
            else:
                v = float(text)
                row[col] = None if col in FLAGS and v == FLAGS[col] else v
        rows.append(row)
    # the file's ET against astropy's TDB of the UTC tag (ERFA dtdb, geocentre)
    tdb = [(Time(r["utc_text"], scale="utc").tdb - J2000_TDB).sec for r in rows]
    worst = max(abs(a - r["et"]) for a, r in zip(tdb, rows))
    # exactly rounded sums (math.fsum): the Rust side adds naively, hence its n * epsilon tolerance
    sums = {c: math.fsum(r[c] for r in rows if r[c] is not None) for c in ("observed", "predicted", "residual", "distance_km")}
    missing = {c: sum(1 for r in rows if r[c] is None) for c in FLAGS}
    keep = lambda r: {k: v for k, v in r.items() if not k.endswith("_text") and k != "doy"}
    return {
        "n": len(rows), "first": keep(rows[0]), "middle": keep(rows[len(rows) // 2]), "last": keep(rows[-1]),
        "sums": sums, "missing": missing,
        "astropy_tdb_minus_file_et_max_abs_s": worst,
        "first_astropy_tdb_j2000_s": tdb[0],
        "min_distance_km": min((r["distance_km"], r["utc_text"]) for r in rows),
    }


result = {name: read(name) for name in ["m63odfxl02_dpx_133630348_00.tab", "m32icl1l02_d1x_133630120_00.tab"]}
OUT.write_text(json.dumps(result, separators=(",", ":")))
print(OUT, OUT.stat().st_size, "bytes")
for k, v in result.items():
    print(k, v["n"], v["missing"], v["astropy_tdb_minus_file_et_max_abs_s"], v["min_distance_km"])
    print("   ", v["first"])
