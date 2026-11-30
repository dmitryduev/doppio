#!/usr/bin/env python3
"""Oracle for the legacy-input switches of doppio-data (tests/legacy.rs).

1. EOP series. Excerpts of the IERS C04 series 05, 08, 14 (legacy) and 20 (current) around the
   observing dates of Duev et al. 2012 (EM081a/b/c: 2010-08-23, 2010-09-20, 2011-03-28) and
   2016 (GR035: 2013-12-28/29) are cut out of the full files into
   crates/doppio-data/tests/data/c04_NN_excerpt.txt (original header and rows, untouched), and
   the differences "legacy minus 20 C04" are computed here with numpy-free Python.
   Full files (pass their directory with --src; skipped if absent, keeping the excerpts):
     curl -o c04_05.txt https://hpiers.obspm.fr/iers/eop/eopc04_05/eopc04_IAU2000.62-now
     curl -o c04_08.txt https://hpiers.obspm.fr/iers/eop/eopc04_08/eopc04_IAU2000.62-now
     curl -o c04_14.txt https://hpiers.obspm.fr/iers/eop/eopc04_14/eopc04_IAU2000.62-now
     curl -o c04_20.txt https://hpiers.obspm.fr/iers/eop/eopc04/eopc04.1962-now
2. Ionosphere product. IGS combined final (what pypride used) versus CODE final global maps of
   2013-12-28 (tests/data/igsg3620.13i.Z, CODG3620.13I.Z), inflated with the system gzip and
   read with fixed-width slicing: rms and maximum |IGS - CODE| over all common epochs and grid
   points, in TECU and in ps of zenith group delay at 8.4 GHz.

Run:  .venv/bin/python -I tools/oracle/data_legacy.py [--src DIR]
Output: crates/doppio-data/tests/fixtures/legacy.json
"""
import argparse, json, math, os, subprocess

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
TESTS = os.path.join(ROOT, "crates/doppio-data/tests")
WINDOWS = [(55428, 55434), (55456, 55462), (55645, 55651), (56651, 56658)]
DATES = {"2010-08-23": 55431, "2010-09-20": 55459, "2011-03-28": 55648, "2013-12-28": 56654, "2013-12-29": 56655}


def is_row(line):
    f = line.split()
    return len(f) >= 14 and len(f[0]) == 4 and f[0].isdigit()


def row_mjd(line, new_format):
    f = line.split()
    return int(float(f[4])) if new_format else int(f[3])


def cut(src, series):
    """Header plus the rows of the windows, byte for byte."""
    lines = open(os.path.join(src, f"c04_{series}.txt"), errors="replace").read().splitlines(keepends=True)
    new = series == "20"
    first = next(i for i, l in enumerate(lines) if is_row(l))
    keep = lines[:first] + [l for l in lines[first:] if is_row(l)
                            and any(a <= row_mjd(l, new) <= b for a, b in WINDOWS)]
    open(os.path.join(TESTS, f"data/c04_{series}_excerpt.txt"), "w").write("".join(keep))


def load(series):
    """mjd -> (x ["], y ["], UT1-UTC [s])"""
    new = series == "20"
    out = {}
    for l in open(os.path.join(TESTS, f"data/c04_{series}_excerpt.txt")):
        if l.startswith("#") or not is_row(l):
            continue
        f = l.split()
        out[row_mjd(l, new)] = tuple(float(v) for v in (f[5:8] if new else f[4:7]))
    return out


def ionex_maps(name):
    raw = open(os.path.join(TESTS, "data", name), "rb").read()
    text = subprocess.run(["gzip", "-dc"], input=raw, capture_output=True, check=True).stdout.decode()
    maps, epoch, values, inside, exponent = {}, None, [], False, None
    for line in text.splitlines():
        label = line[60:].strip()
        if label == "EXPONENT":
            exponent = int(line[:6])
        elif label == "START OF TEC MAP":
            inside, values = True, []
        elif label == "EPOCH OF CURRENT MAP" and inside:
            epoch = tuple(int(v) for v in line[:36].split())
        elif label == "END OF TEC MAP":
            maps[epoch] = values
            inside = False
        elif inside and label != "LAT/LON1/LON2/DLON/H":
            values.extend(int(line[i:i + 5]) for i in range(0, len(line.rstrip()), 5))
    return maps, exponent


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--src", default="")
    args = ap.parse_args()
    for series in ("05", "08", "14", "20"):
        if args.src and os.path.exists(os.path.join(args.src, f"c04_{series}.txt")):
            cut(args.src, series)
    ref = load("20")
    eop = {}
    for series in ("05", "08", "14"):
        table = load(series)
        for date, mjd in DATES.items():
            if mjd in table:
                dx, dy, dut = (table[mjd][i] - ref[mjd][i] for i in range(3))
                eop[f"{series}@{date}"] = {"dx_mas": dx * 1e3, "dy_mas": dy * 1e3, "dut1_us": dut * 1e6}

    igs, e1 = ionex_maps("igsg3620.13i.Z")
    cod, e2 = ionex_maps("CODG3620.13I.Z")
    assert e1 == e2 == -1 and sorted(igs) == sorted(cod)
    diffs = []
    for epoch in igs:
        assert len(igs[epoch]) == len(cod[epoch]) == 71 * 73
        diffs += [(a - b) * 0.1 for a, b in zip(igs[epoch], cod[epoch]) if a != 9999 and b != 9999]
    rms = math.sqrt(sum(d * d for d in diffs) / len(diffs))
    worst = max(abs(d) for d in diffs)
    ps_per_tecu = 40.308193e16 / 299792458.0 / 8.4e9 ** 2 * 1e12
    out = {"_generator": "tools/oracle/data_legacy.py", "eop_minus_c04_20": eop,
           "ionex_igs_minus_code_2013_362": {
               "epochs": len(igs), "points": len(diffs), "rms_tecu": rms, "max_tecu": worst,
               "mean_tecu": sum(diffs) / len(diffs), "ps_per_tecu_8400mhz": ps_per_tecu}}
    path = os.path.join(TESTS, "fixtures/legacy.json")
    json.dump(out, open(path, "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
