#!/usr/bin/env python3
"""Copy (trimmed) real input files into crates/doppio-station/tests/data for parser tests and
for quantifying the legacy switches:

  glo.sit, glo.vel            the pypride station catalogues, verbatim
  legacy_antenna-info.txt     pypride's 2013 antenna-info, ANTENNA_INFO records only
  tpxo72_sample.blq           blocks of pypride's tpxo72.blq (TPXO.7.2, Scherneck's loading
                              provider) for the stations of the EM081c and GR035 experiments
  glo_src_sample.src          rows of pypride's glo.src source catalogue (incl. -1 deg < Dec < 0)
  rfc_2026c_head.*            first records of the raw RFC 2026c station files

Run: .venv/bin/python -I tools/oracle/station_test_data.py
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
LEG = ROOT / ".reference/pypride/src/pypride/cats"
RFC = ROOT / ".notes/downloads/rfc"
OUT = ROOT / "crates/doppio-station/tests/data"
OUT.mkdir(parents=True, exist_ok=True)

BLQ_STATIONS = ["ONSALA60", "WETTZELL", "MEDICINA", "MATERA", "YEBES40M", "METSAHOV", "SVETLOE", "ZELENCHK", "HARTRAO",
                "SESHAN25", "EFLSBERG", "WSTRBORK", "DSS63", "HOBART26", "BADARY", "URUMQI", "KUNMING", "NWNORCIA",
                "PIETOWN", "WARK12M"]


def write(name, text):
    (OUT / name).write_text(text)
    print(f"  {name:28s} {len(text.encode()):7d} bytes")


for f in ("glo.sit", "glo.vel"):
    write(f, (LEG / f).read_text(encoding="latin-1"))
ai = (LEG / "antenna-info.txt").read_text(encoding="latin-1").splitlines()
write("legacy_antenna-info.txt", ai[0] + "\n# pypride cats/antenna-info.txt (2013), records only\n"
      + "\n".join(l for l in ai if l.startswith("ANTENNA_INFO")) + "\n")

lines = (LEG / "tpxo72.blq").read_text(encoding="latin-1").splitlines()
header = [l for l in lines[:40] if l.startswith("$$")]
out, found, i = list(header[:12]), [], 0
while i < len(lines):
    name = lines[i].strip()
    if name in BLQ_STATIONS and not lines[i].startswith("$$"):
        j = i + 1
        block = [lines[i]]
        nums = 0
        while nums < 6:
            block.append(lines[j])
            nums += not lines[j].startswith("$$")
            j += 1
        out += block
        found.append(name)
        i = j
    else:
        i += 1
write("tpxo72_sample.blq", "\n".join(out) + "\n")
print("  BLQ stations:", found, "missing:", [s for s in BLQ_STATIONS if s not in found])
src = (LEG / "glo.src").read_text(encoding="latin-1").splitlines()
rows = [l for l in src if not l.startswith("$") and len(l) > 50]
picked = rows[:40] + [l for l in rows if l[34:37] == "-00"][:12] + [l for l in rows if l[4:12].strip() in ("OJ287", "3C273B", "0851+202", "1226+023", "2136+141", "0234+285")]
write("glo_src_sample.src", "\n".join([l for l in src if l.startswith("$")][:8] + list(dict.fromkeys(picked))) + "\n")
for ext, n in ((".sta", 30), (".vel", 24), (".axof", 40)):
    write("rfc_2026c_head" + ext, "".join(open(RFC / ("rfc_2026c" + ext)).readlines()[:n]))
