"""Oracle for doppio-io `vex` / `experiment`: an independent, regex-based reading of the four real
VEX files with astropy doing the numerics (epochs, sexagesimal angles, unit conversions).

It deliberately does not build a tree: every quantity is pulled out of the comment-stripped text of
its block with a regular expression.

Run:  .venv/bin/python -I tools/oracle/io_vex.py   ->  crates/doppio-io/tests/fixtures/vex.json
"""
import json
import re
from pathlib import Path

import astropy.units as u
from astropy.coordinates import Angle
from astropy.time import Time

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "crates" / "doppio-io" / "tests" / "data"
OUT = ROOT / "crates" / "doppio-io" / "tests" / "fixtures" / "vex.json"
FILES = ["em081c.vex", "n11x1.vex", "n08c1.vix", "GR035.vix"]


def epoch(text):
    """VEX epoch -> [MJD day, seconds of day]; the day comes from astropy's calendar."""
    m = re.fullmatch(r"(\d{4})y(\d{3})d(\d\d)h(\d\d)m(\d\d(?:\.\d+)?)s", text.strip())
    y, doy, h, mi, s = m.groups()
    day = round(Time(f"{y}:{doy}:00:00:00", format="yday", scale="utc").mjd)
    return [day, int(h) * 3600 + int(mi) * 60 + float(s)]


def blocks(text):
    # none of the four files has a '*' inside a quoted string, so a comment is simply '*' to end of line
    text = "\n".join(line.split("*", 1)[0] for line in text.replace("\r\n", "\n").split("\n"))
    parts = re.split(r"^\$([A-Z_]+)\s*;", text, flags=re.M)
    return {parts[i]: parts[i + 1] for i in range(1, len(parts), 2)}


def defs(body, word="def", end="enddef"):
    return [(m.group(1), m.group(2)) for m in re.finditer(rf"\b{word}\s+(\S+?)\s*;(.*?)\b{end}\s*;", body, re.S)]


def one(pattern, body, default=None):
    m = re.search(pattern, body, re.S)
    return m.group(1).strip() if m else default


def quantity(text, unit):
    number, name = text.split()
    return (float(number) * u.Unit(name)).to(unit).value


def angle(text):
    return Angle(text.strip().replace("'", "m").replace('"', "s")).rad


def read(name):
    b = blocks((DATA / name).read_text())
    exper_name = one(r"ref\s+\$EXPER\s*=\s*(\S+?)\s*;", b["GLOBAL"])
    exper = dict(defs(b["EXPER"]))[exper_name]
    out = {
        "file": name,
        "blocks": list(b),
        "n_defs": {k: len(defs(v)) + len(defs(v, "scan", "endscan")) for k, v in b.items()},
        "name": one(r"exper_name\s*=\s*(\S+?)\s*;", exper),
        "description": one(r'exper_description\s*=\s*"([^"]*)"\s*;', exper),
        "nominal_start": None,
        "nominal_stop": None,
    }
    for key in ("nominal_start", "nominal_stop"):
        text = one(rf"exper_{key}\s*=\s*(\S+?)\s*;", exper)
        out[key] = epoch(text) if text else None

    sites, antennas = dict(defs(b["SITE"])), dict(defs(b["ANTENNA"]))
    clocks = {k.upper(): v for k, v in defs(b.get("CLOCK", ""))}
    out["stations"] = []
    for code, body in defs(b["STATION"]):
        site = sites[one(r"ref\s+\$SITE\s*=\s*(\S+?)\s*;", body)]
        ant = antennas[one(r"ref\s+\$ANTENNA\s*=\s*(\S+?)\s*;", body)]
        pos = one(r"site_position\s*=([^;]*);", site).split(":")
        vel = one(r"site_velocity\s*=([^;]*);", site)
        st = {
            "code": code,
            "site_name": one(r"site_name\s*=\s*(\S+?)\s*;", site),
            "site_id": one(r"site_ID\s*=\s*(\S+?)\s*;", site),
            "position": [quantity(p, u.m) for p in pos],
            "velocity": [quantity(v, u.m / u.s) for v in vel.split(":")] if vel else None,
            "position_epoch_mjd": float(e) if (e := one(r"site_position_epoch\s*=\s*([\d.]+)\s*;", site)) else None,
            "axis_type": re.sub(r"\s", "", one(r"axis_type\s*=([^;]*);", ant)),
            "axis_offset": quantity(one(r"axis_offset\s*=([^;]*);", ant), u.m),
            "clocks": [],
        }
        for m in re.finditer(r"clock_early\s*=([^;]*);", clocks.get(code.upper(), "")):
            valid, offset, ref, rate = [f.strip() for f in m.group(1).split(":")]
            st["clocks"].append({
                "valid_from": epoch(valid),
                "offset": quantity(offset, u.s),
                "epoch": epoch(ref),
                # JIVE / SFXC practice: a unit-less rate is in microseconds per second
                "rate": (float(rate) * u.us / u.s).to(u.dimensionless_unscaled).value,
                "rate_as_written": float(rate),
            })
        out["stations"].append(st)

    out["sources"] = []
    for src, body in defs(b["SOURCE"]):
        out["sources"].append({
            "name": src,
            "ra": angle(one(r"\bra\s*=\s*(\S+?)\s*;", body)),
            "dec": angle(one(r"\bdec\s*=\s*(\S+?)\s*;", body)),
            "frame": one(r"ref_coord_frame\s*=\s*(\S+?)\s*;", body),
            "source_type": one(r"source_type\s*=\s*(\S+?)\s*;", body),
        })

    freqs = dict(defs(b["FREQ"]))
    out["modes"] = []
    for mode, body in defs(b["MODE"]):
        setups = []
        for m in re.finditer(r"ref\s+\$FREQ\s*=([^;]*);", body):
            fname, *stations = [f.strip() for f in m.group(1).split(":")]
            fbody = freqs[fname]
            channels = []
            for c in re.finditer(r"chan_def\s*=([^;]*);", fbody):
                f = [x.strip() for x in c.group(1).split(":")]
                channels.append({
                    "id": f[4].lstrip("&"),
                    "sky_freq": quantity(f[1], u.Hz),
                    "sideband": f[2],
                    "bandwidth": quantity(f[3], u.Hz),
                    "bbc": f[5].lstrip("&"),
                })
            rate, unit = one(r"sample_rate\s*=([^;]*);", fbody).split()
            assert unit == "Ms/sec"
            setups.append({"name": fname, "stations": stations, "sample_rate": float(rate) * 1e6, "channels": channels})
        out["modes"].append({"name": mode, "setups": setups})

    out["scans"] = []
    for scan, body in defs(b["SCHED"], "scan", "endscan"):
        stations = [[f.strip() for f in m.group(1).split(":")] for m in re.finditer(r"\bstation\s*=([^;]*);", body)]
        out["scans"].append({
            "name": scan,
            "start": epoch(one(r"\bstart\s*=\s*(\S+?)\s*;", body)),
            "mode": one(r"\bmode\s*=\s*(\S+?)\s*;", body),
            "sources": [m.group(1) for m in re.finditer(r"\bsource\s*=\s*(\S+?)\s*;", body)],
            "stations": "".join(s[0] for s in stations),
            "data_good": [quantity(s[1], u.s) for s in stations],
            "data_stop": [quantity(s[2], u.s) for s in stations],
        })

    out["eop"] = []
    for eop, body in defs(b.get("EOP", "")):
        series = lambda key, unit: [quantity(x, unit) for x in one(rf"{key}\s*=([^;]*);", body).split(":")]
        out["eop"].append({
            "name": eop,
            "tai_utc": quantity(one(r"TAI-UTC\s*=([^;]*);", body), u.s),
            "ref_epoch": epoch(one(r"eop_ref_epoch\s*=\s*(\S+?)\s*;", body)),
            "interval": quantity(one(r"eop_interval\s*=([^;]*);", body).replace("hr", "h"), u.s),
            "ut1_utc": series("ut1-utc", u.s),
            "x_wobble": series("x_wobble", u.rad),
            "y_wobble": series("y_wobble", u.rad),
            "delta_psi": series("delta_psi", u.rad),
            "delta_eps": series("delta_eps", u.rad),
        })
    return out


u.add_enabled_units([u.def_unit("sec", u.s), u.def_unit("usec", u.us), u.def_unit("asec", u.arcsec)])
result = [read(name) for name in FILES]
OUT.write_text(json.dumps(result, separators=(",", ":")))
print(OUT, OUT.stat().st_size, "bytes")
for r in result:
    print(r["file"], r["name"], len(r["scans"]), "scans", len(r["stations"]), "stations", len(r["sources"]), "sources",
          [(m["name"], len(m["setups"])) for m in r["modes"]], len(r["eop"]), "eop")
gr = result[3]
print([(s["code"], s["clocks"][0]["rate"]) for s in gr["stations"] if s["clocks"] and s["clocks"][0]["rate"]][:6])
