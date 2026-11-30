#!/usr/bin/env python3
"""Oracle for doppio-data's leap-seconds.list parser (src/leapsec.rs).

Run:  .venv/bin/python -I tools/oracle/data_leapsec.py
Output: crates/doppio-data/tests/fixtures/leapsec.json

Three sources that do not read leap-seconds.list with doppio's code:
* `erfa_dat`: TAI-UTC from ERFA's built-in table (erfa.dat) on the day before, the day of and
  the day after every 1 Jan / 1 Jul from 1972 to 2027: [mjd, tai_minus_utc].
* `naif0012`: the DELTET/DELTA_AT pairs of the NAIF leap-seconds kernel as [mjd, tai_minus_utc].
* `updated_utc` / `expires_utc`: the `#$` and `#@` NTP timestamps of the test copy of
  leap-seconds.list converted with Python's datetime.
"""
import datetime, json, os, re
import erfa

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
TESTS = os.path.join(ROOT, "crates/doppio-data/tests")
MJD0 = datetime.date(1858, 11, 17)


def mjd(date):
    return (date - MJD0).days


def main():
    dat = []
    for year in range(1972, 2028):
        for month in (1, 7):
            for delta in (-1, 0, 1):
                d = datetime.date(year, month, 1) + datetime.timedelta(days=delta)
                if d.year < 1972:
                    continue
                dat.append([mjd(d), float(erfa.dat(d.year, d.month, d.day, 0.0))])

    tls = open(os.path.join(ROOT, "data/kernels/naif0012.tls")).read()
    block = re.search(r"DELTET/DELTA_AT\s*=\s*\((.*?)\)", tls, re.S).group(1)
    months = {m: i + 1 for i, m in enumerate("JAN FEB MAR APR MAY JUN JUL AUG SEP OCT NOV DEC".split())}
    naif = []
    for dtai, y, mon, d in re.findall(r"(\d+),\s*@(\d+)-([A-Z]+)-(\d+)", block):
        naif.append([mjd(datetime.date(int(y), months[mon], int(d))), float(dtai)])

    ntp0 = datetime.datetime(1900, 1, 1)
    stamps = {}
    for line in open(os.path.join(TESTS, "data/leap-seconds.list")):
        for tag, key in (("#$", "updated_utc"), ("#@", "expires_utc")):
            if line.startswith(tag):
                t = ntp0 + datetime.timedelta(seconds=int(line[2:].split()[0]))
                stamps[key] = t.strftime("%Y-%m-%dT%H:%M:%S")

    out = {"_generator": "tools/oracle/data_leapsec.py", "_erfa": erfa.__version__,
           "erfa_dat": dat, "naif0012": naif, **stamps}
    path = os.path.join(TESTS, "fixtures/leapsec.json")
    json.dump(out, open(path, "w"), indent=None, separators=(",", ":"))
    print("wrote", path, os.path.getsize(path), "bytes;", len(dat), "erfa samples,", len(naif), "naif rows", stamps)


if __name__ == "__main__":
    main()
