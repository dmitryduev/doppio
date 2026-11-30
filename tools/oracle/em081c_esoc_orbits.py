#!/usr/bin/env python3
"""Excerpts of the raw ESOC Flight Dynamics orbit files of Venus Express for EM081c (2011-03-28).

The ESOC FTP area keeps every delivered version of a monthly orbit file, so the orbit that existed
on the observing day can be compared with the final reconstruction:

  _00353  created 2011-03-22: six days before EM081c, i.e. a PREDICTION for 2011-03-28
  _00355  created 2011-03-29: the first delivery after the experiment
  _00357  created 2011-04-12: final (what the ESA SPICE kernel ORVV_T19_110301000000_00357.BSP holds)

Usage (network, about 55 MB into DIR, which is not kept):
  for v in 00353 00355 00357; do curl -sS -o DIR/ORVV_FDLVMA_DA_110301000000_$v.VEX \
      ftp://ssols01.esac.esa.int/pub/data/ESOC/VEX/ORVV_FDLVMA_DA_110301000000_$v.VEX; done
  python -I tools/oracle/em081c_esoc_orbits.py DIR

Writes crates/doppio-validate/tests/data/em081c/ORVV_<version>.excerpt: the blocks (META header and
records, untouched) that overlap 2011-03-28T07:00 .. 13:00 TDB. Read by the example em081c_offsets.
"""
import pathlib
import sys

LO, HI = "2011-03-28T07:00", "2011-03-28T13:00"
out = pathlib.Path(__file__).resolve().parents[2] / "crates/doppio-validate/tests/data/em081c"
out.mkdir(parents=True, exist_ok=True)
for version in ("00353", "00355", "00357"):
    text = (pathlib.Path(sys.argv[1]) / f"ORVV_FDLVMA_DA_110301000000_{version}.VEX").read_text()
    kept = []
    for block in text.split("META_START")[1:]:
        pairs = (line.split("=", 1) for line in block.split("META_STOP")[0].splitlines() if "=" in line)
        meta = {key.strip(): value.strip() for key, value in pairs}
        start, stop = meta["START_TIME"], meta["STOP_TIME"]
        if start < HI and stop > LO:
            kept.append("META_START" + block.rstrip() + "\n")
    (out / f"ORVV_{version}.excerpt").write_text("\n".join(kept))
    print(version, len(kept), "blocks", sum(len(k) for k in kept), "bytes")
