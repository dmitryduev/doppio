"""Build the real-data test inputs of doppio-io (crates/doppio-io/tests/data) from the downloads.

Run from anywhere:  .venv/bin/python -I tools/oracle/io_samples.py
Everything is a verbatim copy or a verbatim subset of rows/records of a real file; the only bytes
written by this script are the group "start packet" numbers and the zero padding of the trimmed ODF.

source -> sample
  vex/em081c.vex, n11x1.vex, n08c1.vix, alfonsoSR_pride/examples_GR035.vix   copied whole
  alfonsoSR_pride/tests_data_EC094A_Ef.del                                  copied whole
  pypride cats/ramp.mex, ramp.vex, ramp1w.mex, sc.freq                      copied whole
  pypride cats/ramp1w.vex                 header + first 300 + last 5 data rows
  gr035_fdets/Fdets.mex2013.12.28.{Ht,Ur}.complete.r2i.txt   header + first 200 detections
  gr035_fdets/Fdets.mex2013.12.28.Ht.complete.r2i.txt -> Fdets.mex2013.12.28.Ht.flyby.r2i.txt
        header + the 601 detections tagged 2013-12-29 07:04:00.5 .. 07:14:00.5 UTC and the last 57
        before the downlink is lost (07:24:00.5 .. 07:24:56.5)
  odf/mromagr2013_107_1605xmmmv1.odf                                        copied whole (8064 B)
  mex_mars_odf/m00odf0l1a_odf_133630350_00.dat   label, identifier, first 10 three-way records,
        two-way + range records tagged 2013-12-29 07:03:50 .. 07:14:10 UTC, the two-way records
        tagged 07:23:50 .. 07:25:08 (end of the coherent downlink), last 5 one-way records,
        the complete DSS-63 ramp group, end-of-file group
  odf/mromagr2016_024_1515x43mv1.odf   label, identifier, first 60 two-way records, the complete
        DSS-43 ramp group (94 records, the last of zero length), end-of-file group
  mex_mars_phobos_2013_363/dsn63/m63odfxl02_dpx_133630348_00.tab   rows tagged 07:04:00.5 .. 07:14:00.5
  mex_mars_phobos_2013_363/m32icl1l02_d1x_133630120_00.tab         first 100 rows
"""
import shutil
import struct
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DL = ROOT / ".notes" / "downloads"
CATS = ROOT / ".reference" / "pypride" / "src" / "pypride" / "cats"
OUT = ROOT / "crates" / "doppio-io" / "tests" / "data"
OUT.mkdir(parents=True, exist_ok=True)

for src, name in [
    (DL / "vex" / "em081c.vex", "em081c.vex"),
    (DL / "vex" / "n11x1.vex", "n11x1.vex"),
    (DL / "vex" / "n08c1.vix", "n08c1.vix"),
    (DL / "alfonsoSR_pride" / "examples_GR035.vix", "GR035.vix"),
    (DL / "alfonsoSR_pride" / "tests_data_EC094A_Ef.del", "EC094A_Ef.del"),
    (CATS / "ramp.mex", "ramp.mex"),
    (CATS / "ramp.vex", "ramp.vex"),
    (CATS / "ramp1w.mex", "ramp1w.mex"),
    (CATS / "sc.freq", "sc.freq"),
    (DL / "odf" / "mromagr2013_107_1605xmmmv1.odf", "mromagr2013_107_1605xmmmv1.odf"),
]:
    shutil.copyfile(src, OUT / name)

# --- ramp1w.vex: header + first 300 + last 5 data rows
lines = (CATS / "ramp1w.vex").read_text().splitlines(keepends=True)
head = [l for l in lines if l.startswith("#")]
data = [l for l in lines if not l.startswith("#") and len(l) > 10]
(OUT / "ramp1w.vex").write_text("".join(head + data[:300] + data[-5:]))

# --- Fdets: header + first 200 detections
for st in ("Ht", "Ur"):
    name = f"Fdets.mex2013.12.28.{st}.complete.r2i.txt"
    lines = (DL / "gr035_fdets" / name).read_text().splitlines(keepends=True)
    (OUT / name).write_text("".join(lines[:204]))

# --- Fdets: the Ht detections of the fly-by window (same span as the level-2 / ODF samples below)
lines = (DL / "gr035_fdets" / "Fdets.mex2013.12.28.Ht.complete.r2i.txt").read_text().splitlines(keepends=True)
keep = [l for l in lines[4:] if "2013-12-29T07:04:00.500" <= l[:23] <= "2013-12-29T07:14:00.500"]
keep += [l for l in lines[4:] if "2013-12-29T07:24:00.500" <= l[:23]]  # the last minute before loss of lock
keep = keep[:601 + 57]
assert len(keep) == 658 and keep[-1].startswith("2013-12-29T07:24:56.500")
(OUT / "Fdets.mex2013.12.28.Ht.flyby.r2i.txt").write_text("".join(lines[:4] + keep))

# --- MaRS level 2 (268-byte CRLF records)
tab = (DL / "mex_mars_phobos_2013_363" / "dsn63" / "m63odfxl02_dpx_133630348_00.tab").read_bytes()
rows = [tab[i:i + 268] for i in range(0, len(tab), 268)]
keep = [r for r in rows if b"2013-12-29T07:04:00.500" <= r[7:30] <= b"2013-12-29T07:14:00.500"]
assert len(keep) == 601
(OUT / "m63odfxl02_dpx_133630348_00.tab").write_bytes(b"".join(keep))
tab = (DL / "mex_mars_phobos_2013_363" / "m32icl1l02_d1x_133630120_00.tab").read_bytes()
(OUT / "m32icl1l02_d1x_133630120_00.tab").write_bytes(tab[:100 * 268])

# --- trimmed ODFs (36-byte big-endian records)
dtype = lambda r: (struct.unpack(">I", r[16:20])[0] >> 7) & 0x3F
tag = lambda r: struct.unpack(">I", r[:4])[0]


def header(k, secondary, length, start):
    return struct.pack(">iIII", k, secondary, length, start) + bytes(20)


def trim_odf(source, target, select):
    """Label, identifier, the orbit-data records chosen by `select`, the complete ramp group, EOF."""
    odf = source.read_bytes()
    recs = [odf[i:i + 36] for i in range(0, len(odf), 36)]
    key = lambda r: struct.unpack(">i", r[:4])[0]
    headers = [i for i, r in enumerate(recs) if r[16:24] == bytes(8) and key(r) != 0]
    assert [key(recs[i]) for i in headers] == [101, 107, 109, 2030, -1]
    h_label, h_ident, h_data, h_ramp, h_eof = headers
    out = [recs[h_label], recs[h_label + 1], recs[h_ident], recs[h_ident + 1]]
    out.append(header(109, 0, 1, len(out)))
    out += select(recs[h_data + 1:h_ramp])  # still time ordered, as in the source
    out.append(header(2030, struct.unpack(">I", recs[h_ramp][4:8])[0], 1, len(out)))
    out += recs[h_ramp + 1:h_eof]
    out.append(header(-1, 0, 0, len(out)))
    blob = b"".join(out)
    (OUT / target).write_bytes(blob + bytes(-len(blob) % 8064))


def mex_selection(orbit):
    seconds_1950 = lambda day_mjd, sod: (day_mjd - 33282) * 86400 + sod
    t0, t1 = seconds_1950(56655, 7 * 3600 + 3 * 60 + 50), seconds_1950(56655, 7 * 3600 + 14 * 60 + 10)
    three = [r for r in orbit if dtype(r) == 13][:10]
    window = [r for r in orbit if dtype(r) in (12, 37) and t0 <= tag(r) <= t1]
    # ... and the last 78 two-way records before the gap (07:23:50.5 .. 07:25:07.5): loss of uplink lock
    t2, t3 = seconds_1950(56655, 7 * 3600 + 23 * 60 + 50), seconds_1950(56655, 7 * 3600 + 25 * 60 + 8)
    window += [r for r in orbit if dtype(r) == 12 and t2 <= tag(r) <= t3]
    one = [r for r in orbit if dtype(r) == 11][-5:]
    return three + window + one


trim_odf(DL / "mex_mars_odf" / "m00odf0l1a_odf_133630350_00.dat", "m00odf0l1a_odf_133630350_00.trimmed.dat", mex_selection)
# MRO at DSS-43: first 60 two-way records; its ramp group ends with a zero-length record
trim_odf(DL / "odf" / "mromagr2016_024_1515x43mv1.odf", "mromagr2016_024_1515x43mv1.trimmed.odf", lambda orbit: orbit[:60])

total = 0
for p in sorted(OUT.iterdir()):
    total += p.stat().st_size
    print(f"{p.stat().st_size:9d}  {p.name}")
print(f"{total:9d}  total")
assert total < 1_500_000
