#!/usr/bin/env python3
"""Oracle for doppio-data's SPK summary reader (src/daf.rs): segment summaries read by SPICE.

Run:  .venv/bin/python -I tools/oracle/data_daf.py
Needs spiceypy. Small kernels come from crates/doppio-data/tests/data; large ones are looked up
under --data (default: data at the repository root, the DOPPIO_DATA layout) and skipped when absent.
Output: crates/doppio-data/tests/fixtures/daf.json

For every file: ND/NI, the number of segments, and per segment (all of them when there are at
most 40, else the first 3 and last 3) the SPICE summary (start/stop ET [s past J2000 TDB],
target, center, frame, type), the segment name and the TDB calendar strings of start/stop as
formatted by SPICE (an independent check of doppio's ET -> Epoch<Tdb> conversion).
`DE405_first11records.BSP` is the head of the ESA DE405.BSP (a big-endian pre-N0052 file):
SPICE needs the whole file, so its summaries are read from the full copy when available and
otherwise kept from the previous run.
"""
import argparse, json, os, sys
import spiceypy as sp

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
TESTS = os.path.join(ROOT, "crates/doppio-data/tests")
# TDB calendar date, rounded (TIMOUT truncates by default) to the microsecond
PICTURE = "YYYY-MM-DDTHR:MN:SC.###### ::TDB ::RND"


def summaries(path):
    h = sp.dafopr(path)
    nd, ni = sp.dafhsf(h)
    segs = []
    sp.dafbfs(h)
    while sp.daffna():
        dc, ic = sp.dafus(sp.dafgs(), nd, ni)
        segs.append({
            "start_et": float(dc[0]), "stop_et": float(dc[1]),
            "target": int(ic[0]), "center": int(ic[1]), "frame": int(ic[2]), "type": int(ic[3]),
            "name": sp.dafgn().strip(),
            "start_tdb": sp.timout(float(dc[0]), PICTURE),
            "stop_tdb": sp.timout(float(dc[1]), PICTURE),
        })
    sp.dafcls(h)
    out = {"nd": int(nd), "ni": int(ni), "count": len(segs),
           "sum_start_et": sum(s["start_et"] for s in segs), "sum_stop_et": sum(s["stop_et"] for s in segs)}
    if len(segs) <= 40:
        out["segments"] = segs
    else:
        out["first"], out["last"] = segs[:3], segs[-3:]
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default=os.path.join(ROOT, "data"))
    ap.add_argument("--de405", default=os.path.join(
        ROOT, ".notes/downloads/mex_mars_phobos_2013_363/spice/DE405.BSP"))
    args = ap.parse_args()
    sp.furnsh(os.path.join(args.data, "kernels/naif0012.tls"))  # for timout only
    out_path = os.path.join(TESTS, "fixtures/daf.json")
    old = json.load(open(out_path)) if os.path.exists(out_path) else {}
    out = {"_generator": "tools/oracle/data_daf.py", "_spice": sp.tkvrsn("TOOLKIT")}
    out["tests/data/ESTRACK_V07.BSP"] = summaries(os.path.join(TESTS, "data/ESTRACK_V07.BSP"))
    if os.path.exists(args.de405):
        head = open(args.de405, "rb").read(11 * 1024)
        assert head == open(os.path.join(TESTS, "data/DE405_first11records.BSP"), "rb").read()
        out["tests/data/DE405_first11records.BSP"] = summaries(args.de405)
    elif "tests/data/DE405_first11records.BSP" in old:
        out["tests/data/DE405_first11records.BSP"] = old["tests/data/DE405_first11records.BSP"]
    for rel in ["kernels/de440s.bsp",
                "esa/MARS-EXPRESS/spk/ORMM_T19_131201000000_01033.BSP",
                "esa/VENUS-EXPRESS/spk/ORVV_T19_110301000000_00357.BSP",
                "esa/VENUS-EXPRESS/spk/ORVV__110301000000_00357.BSP"]:
        path = os.path.join(args.data, rel)
        if os.path.exists(path):
            out[rel] = summaries(path)
        elif rel in old:
            out[rel] = old[rel]
        else:
            print(f"skip {rel}: not under {args.data}", file=sys.stderr)
    json.dump(out, open(out_path, "w"), indent=1)
    print("wrote", out_path, os.path.getsize(out_path), "bytes")


if __name__ == "__main__":
    main()
