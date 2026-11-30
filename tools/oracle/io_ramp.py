"""Oracle for doppio-io `ramp` (legacy pypride ramp tables).

The tables are read the way legacy pypride reads them (`vintlib.freqRamp`: `datetime.strptime` with
"%Y-%m-%d %H:%M:%S.%f", whitespace split), the calendar comes from astropy, and the legacy lookup
(first row in file order with t_start <= t <= t_stop; f = f0 + df * (t - t_start), datetime
arithmetic at microsecond resolution) is re-implemented literally to give the reference for the
`legacy_first_match` switch.

Run:  .venv/bin/python -I tools/oracle/io_ramp.py   ->  crates/doppio-io/tests/fixtures/ramp.json
"""
import datetime
import json
import math
from pathlib import Path

from astropy.time import Time

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "crates" / "doppio-io" / "tests" / "data"
OUT = ROOT / "crates" / "doppio-io" / "tests" / "fixtures" / "ramp.json"
FMT = "%Y-%m-%d %H:%M:%S.%f"


def day_sec(dt):
    day = int(math.floor(Time(dt, scale="utc").mjd))  # the label only: no time-scale conversion
    return [day, dt.hour * 3600 + dt.minute * 60 + dt.second + dt.microsecond * 1e-6]


def legacy_rows(name):
    rows = []
    for line in (DATA / name).read_text().splitlines(keepends=True):
        if line[0] != "#" and len(line) > 10:
            f = line.split()
            rows.append([datetime.datetime.strptime(f[0] + " " + f[1], FMT), datetime.datetime.strptime(f[2] + " " + f[3], FMT),
                         float(f[4]), float(f[5])] + f[6:7])
    return rows


def legacy_lookup(rows, t):
    for r in rows:
        if r[0] <= t <= r[1]:
            return {"station": r[4], "f0": r[2], "rate": r[3], "freq": r[2] + r[3] * (t - r[0]).total_seconds(), "start": day_sec(r[0])}
    return None


result = {}
for name in ("ramp.mex", "ramp.vex"):
    rows = legacy_rows(name)
    result[name] = {"rows": [{"start": day_sec(r[0]), "end": day_sec(r[1]), "f0": r[2], "rate": r[3], "station": r[4]} for r in rows]}

mex = legacy_rows("ramp.mex")
probes = [
    "2013-12-29 06:45:51.274000",  # uplink transmit time of the DSS-63 two-way data received 07:09:00.5 (fly-by)
    "2013-12-29 07:03:36.000000",  # boundary between two rows
    "2013-12-29 07:04:00.000000",  # DSS-63 retuned
    "2013-12-29 07:09:00.000000",
    "2013-12-29 03:21:32.500000",  # in the -1000 Hz/s acquisition sweep
    "2013-12-29 03:22:27.000000",  # +500 Hz/s
    "2013-12-29 03:24:00.250000",  # -496.69 Hz/s
    "2013-12-29 07:55:00.000000",  # +497.97 Hz/s
    "2013-12-29 01:00:00.000000",  # New Norcia
    "2013-12-28 12:00:00.000000",  # gap
    "2014-07-21 20:00:00.000000",  # only the (mis-dated?) CEBREROS row
    "2014-07-22 00:00:00.000000",  # NWNORCIA and CEBREROS rows overlap: legacy takes the first in file order
    "2014-07-22 18:00:00.000000",
    "2015-11-06 05:18:37.000000",  # last instant of the table
]
result["ramp.mex"]["probes"] = []
for p in probes:
    t = datetime.datetime.strptime(p, FMT)
    covering = sorted({r[4] for r in mex if r[0] <= t <= r[1]})
    result["ramp.mex"]["probes"].append({"t": day_sec(t), "text": p, "legacy": legacy_lookup(mex, t), "stations_covering": covering})

# overlaps between rows of different stations (what makes the legacy first-match rule matter)
overlaps = []
for i, a in enumerate(mex):
    for b in mex[i + 1:]:
        if a[4] != b[4] and a[0] < b[1] and b[0] < a[1]:
            overlaps.append({"a": [a[4], day_sec(a[0]), day_sec(a[1]), a[2]], "b": [b[4], day_sec(b[0]), day_sec(b[1]), b[2]]})
result["ramp.mex"]["overlaps"] = overlaps

one_way = legacy_rows("ramp1w.vex")
result["ramp1w.vex"] = {
    "n": len(one_way),
    "rows": [{"start": day_sec(r[0]), "end": day_sec(r[1]), "f0": r[2], "rate": r[3]} for r in one_way[:5] + one_way[-5:]],
    # slope of the tabulated f0 series over the contiguous first block vs the rate column
    "f0_slope_hz_per_s": (one_way[299][2] - one_way[0][2]) / (one_way[299][0] - one_way[0][0]).total_seconds(),
    "rate_column": one_way[0][3],
}
OUT.write_text(json.dumps(result, separators=(",", ":")))
print(OUT, OUT.stat().st_size, "bytes")
for p in result["ramp.mex"]["probes"]:
    print(p["text"], p["stations_covering"], p["legacy"] and (p["legacy"]["station"], p["legacy"]["freq"]))
print("overlaps:", overlaps)
print(result["ramp1w.vex"]["f0_slope_hz_per_s"], result["ramp1w.vex"]["rate_column"])
