#!/usr/bin/env python3
"""Extract the IERS Conventions (2010) reference test cases used by doppio-station.

Source: .notes/downloads/iers_testcases.json (transcribed verbatim from the 'Test case' blocks of
the IERS Fortran headers and machine-checked against them).
Output: crates/doppio-station/tests/fixtures/iers_testcases.json

Run: .venv/bin/python -I tools/oracle/station_iers_cases.py
"""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / ".notes/downloads/iers_testcases.json"
OUT = ROOT / "crates/doppio-station/tests/fixtures/iers_testcases.json"
KEEP = ["DEHANTTIDEINEL", "ST1IDIU", "ST1ISEM", "ST1L1", "STEP2DIU", "STEP2LON", "HARDISP", "TDFRPH", "ARG2", "OPOLELOAD"]

src = json.loads(SRC.read_text())
out = {k: {kk: vv for kk, vv in src[k].items() if kk != "source"} for k in KEEP}
OUT.write_text(json.dumps(out, indent=1) + "\n")
print(f"wrote {OUT} ({OUT.stat().st_size} bytes)")
