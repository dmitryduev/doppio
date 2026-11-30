"""Oracle for doppio-io `del` (SFXC delay tables).

1. An independent `struct` decode of the real file EC094A_Ef.del (written by the `pride` package).
2. Two synthetic tables serialised here exactly the way the two other writers do it, so that the
   Rust writer must reproduce their bytes from the same content:
   * legacy pypride (`classes.py` bindel.dump: struct '<i2sx', '<80sxi', '<7d', blank-padded source);
   * SFXC version 1 (`generate_delay_model_calc.c`: header 11 / version 1 / n_padding 1 / 3-char
     name, 81-byte NUL-padded scan name, 81-byte blank-padded source name, int32 MJD, 7 doubles).
   The row values are arbitrary but finite; one scan crosses midnight (t > 86400).

Run:  .venv/bin/python -I tools/oracle/io_del.py   ->  crates/doppio-io/tests/fixtures/del.json
"""
import json
import random
import struct
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "crates" / "doppio-io" / "tests" / "data"
OUT = ROOT / "crates" / "doppio-io" / "tests" / "fixtures" / "del.json"

# ---------------------------------------------------------------- 1. real file
b = (DATA / "EC094A_Ef.del").read_bytes()
(header_size,) = struct.unpack_from("<i", b, 0)
header = b[4:4 + header_size]
at = 4 + header_size
scans = []
total_rows, delay_sum = 0, 0.0
while at < len(b):
    scan, source = b[at:at + 81], b[at + 81:at + 162]
    (mjd,) = struct.unpack_from("<i", b, at + 162)
    at += 166
    rows = []
    while True:
        row = struct.unpack_from("<7d", b, at)
        at += 56
        if row[0] == 0 and row[4] == 0:
            break
        rows.append(row)
    total_rows += len(rows)
    for r in rows:
        delay_sum += r[4]
    scans.append({
        "scan": scan.rstrip(b"\0 ").decode(),
        "source": source.rstrip(b"\0 ").decode(),
        "mjd": mjd,
        "n": len(rows),
        "first": rows[0],
        "last": rows[-1],
    })
real = {
    "header_size": header_size,
    "version": struct.unpack_from("<i", header, 0)[0],
    "station": header[-3:-1].decode(),
    "source_pad": source[79],
    "n_scans": len(scans),
    "n_rows": total_rows,
    "delay_sum": delay_sum,
    "scans": scans,
}

# ---------------------------------------------------------------- 2. synthetic tables
rng = random.Random(56655)


def make_scans(with_names):
    out = []
    for k, (source, mjd, t0, n) in enumerate([("J1232-0224", 56654, 63600.0, 5), ("M363-0700", 56654, 86398.0, 6), ("3C84", 56655, 1.0, 3)]):
        rows = []
        for i in range(n):
            t = t0 + i
            rows.append([t, rng.uniform(-6e6, 6e6), rng.uniform(-6e6, 6e6), rng.uniform(-6e6, 6e6),
                         rng.uniform(-0.021, 0.021), rng.uniform(-3, 3) if k == 1 else 0.0, 1.0])
        out.append({"scan": f"No{k + 1:04d}" if with_names else "", "source": source, "mjd": mjd, "rows": rows})
    return out


def legacy_bytes(station, scans, negate_phase):
    out = struct.pack("<i2sx", 3, station.encode())
    for s in scans:
        out += struct.pack("<80sxi", f"{s['source']:<80s}".encode(), s["mjd"])
        for t, uu, v, w, d, p, a in s["rows"]:
            out += struct.pack("<7d", t, uu, v, w, d, -p if negate_phase else p, a)
        out += struct.pack("<7d", *([0.0] * 7))
    return out


def sfxc_v1_bytes(station, scans, n_padding):
    out = struct.pack("<iii", 11, 1, n_padding) + station.encode() + b"\0"
    for s in scans:
        out += s["scan"].encode().ljust(81, b"\0")
        out += s["source"].encode().ljust(80, b" ") + b"\0"
        out += struct.pack("<i", s["mjd"])
        for row in s["rows"]:
            out += struct.pack("<7d", *row)
        out += struct.pack("<7d", *([0.0] * 7))
    return out


legacy_scans, v1_scans = make_scans(False), make_scans(True)
synthetic = {
    "legacy": {"station": "Ht", "scans": legacy_scans, "hex": legacy_bytes("Ht", legacy_scans, False).hex(),
               "hex_negated_phase": legacy_bytes("Ht", legacy_scans, True).hex()},
    "v1": {"station": "Ur", "n_padding": 1, "scans": v1_scans, "hex": sfxc_v1_bytes("Ur", v1_scans, 1).hex()},
}
OUT.write_text(json.dumps({"real": real, "synthetic": synthetic}, separators=(",", ":")))
print(OUT, OUT.stat().st_size, "bytes;", real["n_scans"], "scans,", real["n_rows"], "rows, sum(delay) =", real["delay_sum"])
