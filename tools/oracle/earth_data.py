#!/usr/bin/env python3
"""Prepare the small real-data test inputs of doppio-earth (crates/doppio-earth/tests/data).

* EOP excerpts, each a contiguous block of daily records with the original header:
  - IERS 20 C04 and finals2000A.all as shipped by the `astropy-iers-data` package
    (verbatim copies of hpiers.obspm.fr/iers/eop/eopc04/eopc04.1962-now and
    maia.usno.navy.mil/ser7/finals2000A.all);
  - pypride's bundled `cats/eopc04.cat` (IERS 14 C04 "IAU2000" layout as served by
    hpiers.obspm.fr/iers/series/opa/eopc04_IAU2000 around 2017-12-30, with its rapid and
    predicted tail).
* HF-EOP models and reference outputs of the IERS HF-EOP working group (J. Gipson),
  ivscc.gsfc.nasa.gov/hfeop_wg/{models,software}.

Run: .venv/bin/python -I tools/oracle/earth_data.py
"""
import shutil
from pathlib import Path

import astropy_iers_data

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "crates/doppio-earth/tests/data"
IERS = Path(astropy_iers_data.__file__).parent / "data"


def excerpt(src, dst, mjd_col, first, last, header_lines):
    """Copy the header and the records with first <= MJD <= last (MJD = whitespace field mjd_col)."""
    lines = src.read_text().splitlines(keepends=True)
    keep = lines[:header_lines]
    for line in lines[header_lines:]:
        f = line.split()
        if f and first <= float(f[mjd_col]) <= last:
            keep.append(line)
    dst.write_text("".join(keep))
    print(f"{dst.relative_to(ROOT)}: {len(keep) - header_lines} records, {dst.stat().st_size} bytes")


def excerpt_finals(src, dst, first, last):
    lines = [l for l in src.read_text().splitlines(keepends=True) if first <= float(l[7:15]) <= last]
    dst.write_text("".join(lines))
    print(f"{dst.relative_to(ROOT)}: {len(lines)} records, {dst.stat().st_size} bytes")


eop = OUT / "eop"
eop.mkdir(parents=True, exist_ok=True)
c20 = IERS / "eopc04.1962-now"
excerpt(c20, eop / "eopc04_20.2016-2017.txt", 4, 57700, 57800, 6)  # leap second 2017-01-01
excerpt(c20, eop / "eopc04_20.tail.txt", 4, 61200, 1e9, 6)  # the end of the series
fin = IERS / "finals2000A.all"
excerpt_finals(fin, eop / "finals2000A.head.all", 0, 41723)  # 1973: 19xx years, predicted nutation
excerpt_finals(fin, eop / "finals2000A.2016-2017.all", 57700, 57800)
excerpt_finals(fin, eop / "finals2000A.tail.all", 61200, 1e9)  # rapid, predictions, blank tail
c14 = ROOT / ".reference/pypride/src/pypride/cats/eopc04.cat"
excerpt(c14, eop / "eopc04_14.2011-03.cat", 3, 55630, 55670, 14)  # EM081c, 2011-03-28
excerpt(c14, eop / "eopc04_14.2013-12.cat", 3, 56630, 56680, 14)  # GR035, 2013-12-28/29
excerpt(c14, eop / "eopc04_14.tail.cat", 3, 57700, 1e9, 14)  # leap second, rapid + predicted tail

hf = OUT / "hfeop"
hf.mkdir(parents=True, exist_ok=True)
src = ROOT / ".notes/downloads/hfeop"
for model in ("2017a_astro", "madzak", "abn_comb_2012", "fes2012"):
    shutil.copy(src / "models" / f"{model}_xyu.txt", hf)
    shutil.copy(src / "software" / f"{model}_xyu.out", hf)
print("hfeop:", sum(f.stat().st_size for f in hf.iterdir()), "bytes")
