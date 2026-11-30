#!/usr/bin/env python3
"""Oracle for the ITRF2020 station motion model: an independent Python reading of the raw
ITRF2020-u2024 VLBI SSC and PSD files (tools/oracle/station_common.py; numpy + ERFA for the
geodetic rotation) and X(t) = X0(SOLN) + V(SOLN) (t - 2020.0) + PSD(t) at a set of dates for
well-known stations, every station with a post-seismic model and stations with several solutions.

Output: crates/doppio-station/tests/fixtures/itrf_positions.json
Run: .venv/bin/python -I tools/oracle/station_itrf.py
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from station_common import *  # noqa: E402,F403

OUT = CRATE / "tests/fixtures/itrf_positions.json"
ns = read_ns_codes()
frame, epoch, entries = read_ssc(DL / "itrf2020/ITRF2020-u2024_VLBI.SSC.txt")
psd = read_psd(DL / "itrf2020/ITRF2020-u2024-psd-vlbi.dat")
itrf = itrf_names(entries, ns)

DATES = [(1995, 6, 1), (2003, 1, 1), (2011, 3, 28), (2011, 3, 12), (2013, 12, 29), (2020, 1, 1), (2026, 11, 21)]
WELL_KNOWN = ["ONSALA60", "WETTZELL", "HARTRAO", "KOKEE", "EFLSBERG", "MEDICINA", "NOTO", "YEBES40M", "METSAHOV", "SVETLOE",
              "ZELENCHK", "BADARY", "URUMQI", "KUNMING", "TIANMA65", "SESHAN25", "HOBART26", "HOBART12", "WARK12M",
              "PIETOWN", "MK-VLBA", "BR-VLBA", "TIDBIN64", "DSS65A", "NYALES20", "FORTLEZA", "WESTFORD", "MATERA"]
names = list(dict.fromkeys(WELL_KNOWN + [n for n, (e, _) in itrf.items() if e["cdp"] in psd or len(e["solns"]) > 2]))
out, invalid = [], []
for n in names:
    e = itrf[n][0]
    for y, m, d in DATES:
        mjd = mjd_ymd(y, m, d)
        x = itrf_position(e, epoch, psd, mjd)
        if x is None:  # no ITRF solution covers this date
            invalid.append(dict(station=n, date=f"{y:04d}-{m:02d}-{d:02d}", mjd=mjd))
            continue
        out.append(dict(station=n, date=f"{y:04d}-{m:02d}-{d:02d}", mjd=mjd, xyz=x.tolist(),
                        psd_mm=float(np.linalg.norm(psd_xyz(psd.get(e["cdp"], []), x, mjd)) * 1e3)))
# every mapped station at the GR035 epoch: used to quantify the legacy catalogue epoch defect
all_2013 = {}
for n, (e, _) in itrf.items():
    x = itrf_position(e, epoch, psd, mjd_ymd(2013, 12, 29))
    if x is not None:
        all_2013[n] = x.tolist()
OUT.write_text(json.dumps(dict(frame=frame, epoch_year=epoch, n_stations=len(itrf), positions=out, invalid=invalid, all_2013_12_29=all_2013), indent=None) + "\n")
print(f"wrote {OUT} ({OUT.stat().st_size} bytes): {len(names)} stations x {len(DATES)} dates = {len(out)} positions + {len(invalid)} without a valid solution; max PSD {max(o['psd_mm'] for o in out):.1f} mm")
