"""Oracle for doppio-io `text`: sexagesimal parsing and formatting against astropy.coordinates.Angle.

Run:  .venv/bin/python -I tools/oracle/io_text.py   ->  crates/doppio-io/tests/fixtures/text.json
"""
import json
import random
from pathlib import Path

import astropy.units as u
from astropy.coordinates import Angle

OUT = Path(__file__).resolve().parents[2] / "crates" / "doppio-io" / "tests" / "fixtures" / "text.json"
OUT.parent.mkdir(parents=True, exist_ok=True)
rng = random.Random(20131229)


def astropy_text(sign, a, b, c):
    """The same angle in a notation astropy parses unambiguously."""
    return f"{sign}{a}d{b}m{c}s"


parse = []
styles = [
    lambda s, a, b, c: f"{s}{a} {b} {c}",
    lambda s, a, b, c: f"{s}{a}:{b}:{c}",
    lambda s, a, b, c: f"{s}{a}d{b}'{c}\"",
    lambda s, a, b, c: f"{s}{a}h{b}m{c}s",
]
for k in range(240):
    # every fourth case sits in the band the legacy code gets wrong: -1 < value < 0
    lead = 0 if k % 4 == 0 else rng.randrange(0, 90)
    sign = "-" if k % 2 == 0 else rng.choice(["", "+"])
    a = f"{lead:02d}"
    b = f"{rng.randrange(0, 60):02d}"
    c = f"{rng.uniform(0, 59.999999):0{rng.choice([2, 6, 9, 11])}.{rng.choice([0, 3, 6, 8])}f}"
    if float(c) >= 60:
        c = "59"
    text = styles[k % 4](sign, a, b, c)
    # astropy: value in units of the leading field, sign applied to the whole angle
    value = Angle(astropy_text(sign, a, b, c)).deg
    parse.append({"text": text, "value": value})
assert any(p["value"] < 0 and p["value"] > -1 for p in parse)

fmt = []
cases = [11.99999999, -0.5, -1e-9, 0.0, 5.25, 23.9999999999, -89.99999999, 12.5333377811]
cases += [rng.uniform(-90, 90) for _ in range(60)]
for value in cases:
    for decimals in (0, 2, 3, 7):
        a = Angle(value, u.deg)
        fmt.append({
            "value": value,
            "decimals": decimals,
            "colon": a.to_string(sep=":", precision=decimals, pad=True),
            "dms_plus": a.to_string(sep=("d", "'", '"'), precision=decimals, pad=True, alwayssign=True),
        })

OUT.write_text(json.dumps({"parse": parse, "format": fmt}, indent=0))
print(OUT, OUT.stat().st_size, "bytes;", len(parse), "parse cases,", len(fmt), "format cases")
for f in fmt[:12]:
    print(f)
