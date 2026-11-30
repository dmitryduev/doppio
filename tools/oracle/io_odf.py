"""Oracle for doppio-io `odf` (DSN Orbit Data File, TRK-2-18 Change 3).

An independent decoder: every 36-byte record is turned into one 288-bit integer and the items of
TRK-2-18 Tables 3-1b / 3-3b / 3-4b are peeled off in document order by their bit widths (the Rust
reader works on 32-bit words with shifts and masks instead).

Outputs
  * every Doppler record and ramp of the three test samples (the complete small MRO file, the
    trimmed Mars Express DSS-63 file and the trimmed MRO DSS-43 file);
  * if the full downloads are present: the ODF vs MaRS level-2 comparison over the whole DSS-63 pass
    (documentation of the 1-s time-tag defect of the level-2 product; not needed by `cargo test`).

Run:  .venv/bin/python -I tools/oracle/io_odf.py   ->  crates/doppio-io/tests/fixtures/odf.json
"""
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "crates" / "doppio-io" / "tests" / "data"
DL = ROOT / ".notes" / "downloads"
OUT = ROOT / "crates" / "doppio-io" / "tests" / "fixtures" / "odf.json"
MJD_1950 = 33282  # 1950-01-01: JD 2433282.5


class Bits:
    """MSB-first reader over one record."""

    def __init__(self, record):
        self.value, self.left = int.from_bytes(record, "big"), len(record) * 8

    def u(self, n):
        self.left -= n
        return (self.value >> self.left) & ((1 << n) - 1)

    def s(self, n):
        v = self.u(n)
        return v - (1 << n) if v >> (n - 1) else v


def utc(seconds, fraction):
    return [MJD_1950 + seconds // 86400, seconds % 86400 + fraction]


def decode(blob):
    assert len(blob) % 36 == 0
    recs = [blob[i:i + 36] for i in range(0, len(blob), 36)]
    out = {"doppler": [], "ramps": [], "other_data": {}, "other_groups": []}
    group = None
    for r in recs:
        b = Bits(r)
        if r[16:24] == bytes(8):  # words 5 and 6 zero: group header
            key, secondary = b.s(32), b.u(32)
            if key == -1:
                break
            group = key
            if key == 2030:
                out["ramps"].append({"station": secondary, "segments": []})
            elif key != 109:
                out["other_groups"].append([key, 0])
            continue
        if group == 101:
            out["label"] = {
                "system_id": r[0:8].decode().strip(), "program_id": r[8:16].decode().strip(),
                "spacecraft_id": int.from_bytes(r[16:20], "big"),
                "creation_date": int.from_bytes(r[20:24], "big"), "creation_time": int.from_bytes(r[24:28], "big"),
            }
            out["other_groups"][-1][1] += 1
        elif group == 109:
            t, ms, dl_delay, obs_i, obs_f = b.u(32), b.u(10), b.u(22), b.s(32), b.s(32)
            fmt, rx, tx, net, dtype = b.u(3), b.u(7), b.u(7), b.u(2), b.u(6)
            dl, ul, exc, bad = b.u(2), b.u(2), b.u(2), b.u(1)
            b.u(7), b.u(10), b.u(1)  # items 15-17
            ref_hi, ref_lo = b.u(22), b.u(24)
            b.s(20)  # item 20
            compression, ul_delay = b.u(22), b.u(22)
            assert b.left == 0 and fmt == 2
            if dtype not in (11, 12, 13):
                out["other_data"][dtype] = out["other_data"].get(dtype, 0) + 1
                continue
            out["doppler"].append({
                "time": utc(t, ms / 1000),
                "observable": obs_i + obs_f * 1e-9,
                "count_time": compression / 100,
                "ref_freq": (ref_hi * 2 ** 24 + ref_lo) / 1000,
                "data_type": dtype, "rx": rx, "tx": tx, "network": net,
                "dl_band": dl, "ul_band": ul, "exciter_band": exc, "valid": bad == 0,
                "dl_delay": dl_delay * 1e-9, "ul_delay": ul_delay * 1e-9,
            })
        elif group == 2030:
            t0, t0_ns, rate_i, rate_f = b.u(32), b.u(32), b.s(32), b.s(32)
            ghz, station, hz, nhz = b.u(22), b.u(10), b.u(32), b.u(32)
            t1, t1_ns = b.u(32), b.u(32)
            assert station == out["ramps"][-1]["station"]
            out["ramps"][-1]["segments"].append({
                "start": utc(t0, t0_ns * 1e-9), "end": utc(t1, t1_ns * 1e-9),
                "f0": ghz * 10 ** 9 + hz + nhz * 1e-9, "rate": rate_i + rate_f * 1e-9,
            })
        else:
            out["other_groups"][-1][1] += 1
    out["other_data"] = sorted(out["other_data"].items())
    return out


SAMPLES = ["mromagr2013_107_1605xmmmv1.odf", "m00odf0l1a_odf_133630350_00.trimmed.dat", "mromagr2016_024_1515x43mv1.trimmed.odf"]
result = {name: decode((DATA / name).read_bytes()) for name in SAMPLES}

# ---------------------------------------------------------------- full pass: ODF vs MaRS level 2
full_odf = DL / "mex_mars_odf" / "m00odf0l1a_odf_133630350_00.dat"
full_l2 = DL / "mex_mars_phobos_2013_363" / "dsn63" / "m63odfxl02_dpx_133630348_00.tab"
if full_odf.exists() and full_l2.exists():
    odf = decode(full_odf.read_bytes())
    two_way = {round(d["time"][0] * 86400 + d["time"][1], 3): d for d in odf["doppler"] if d["data_type"] == 12}
    stats = {}
    rows = []
    for line in full_l2.read_text().splitlines():
        c = line.split()
        h, m, s = c[1][11:].split(":")
        day = 56655 if c[1].startswith("2013-12-29") else None
        rows.append((day * 86400 + int(h) * 3600 + int(m) * 60 + float(s), float(c[8])))
    for shift in (-1.0, 0.0, 1.0):
        diffs = [abs(880 / 749 * two_way[k]["ref_freq"] - two_way[k]["observable"] - f)
                 for t, f in rows if (k := round(t + shift, 3)) in two_way]
        stats[f"shift_{shift:+.0f}s"] = {"matched": len(diffs), "max_abs_hz": max(diffs), "mean_abs_hz": sum(diffs) / len(diffs)}
    # the same identity in exact rational arithmetic (the f64 above is limited by its 1.9e-6 Hz ulp)
    exact = {}
    blob = full_odf.read_bytes()
    for r in (blob[i:i + 36] for i in range(0, len(blob), 36)):
        b = Bits(r)
        if r[16:24] == bytes(8):
            continue
        t, ms, _, obs_i, obs_f = b.u(32), b.u(10), b.u(22), b.s(32), b.s(32)
        b.u(19)
        if b.u(6) == 12:
            b.u(7 + 18)
            ref_mhz = b.u(46)
            exact[(t, ms)] = Fraction(880, 749) * Fraction(ref_mhz, 1000) - obs_i - Fraction(obs_f, 10 ** 9)
    worst = Fraction(0)
    for line in full_l2.read_text().splitlines():
        c = line.split()
        h, m, sec = c[1][11:].split(":")
        t = (56655 - MJD_1950) * 86400 + int(h) * 3600 + int(m) * 60 + int(sec[:2]) - 1
        if (t, int(sec[3:])) in exact:
            worst = max(worst, abs(exact[(t, int(sec[3:]))] - Fraction(c[8])))
    stats["shift_-1s"]["max_abs_hz_exact"] = float(worst)
    result["full_pass_odf_vs_l2"] = {
        "comment": "f_sky(L2 row tagged t) - [880/749 f_ref - Obs](ODF record tagged t + shift)",
        "odf_two_way_records": len(two_way), "l2_rows": len(rows), **stats,
        "counts_by_type": {str(k): sum(1 for d in odf["doppler"] if d["data_type"] == k) for k in (11, 12, 13)},
    }
    print(json.dumps(result["full_pass_odf_vs_l2"], indent=1))

OUT.write_text(json.dumps(result, separators=(",", ":")))
print(OUT, OUT.stat().st_size, "bytes")
for name in SAMPLES:
    r = result[name]
    print(name, r["label"], len(r["doppler"]), "doppler", [(g["station"], len(g["segments"])) for g in r["ramps"]], r["other_data"], r["other_groups"])
