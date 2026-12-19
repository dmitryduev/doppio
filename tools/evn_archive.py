#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy>=1.24", "astropy>=6", "certifi>=2024.2.2"]
# ///
"""Discover EVN experiments and reproduce a Mars Express FITS-IDI visibility check."""

import argparse
import csv
import datetime as dt
import gzip
import hashlib
import io
import itertools
import json
import re
import ssl
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import Request, urlopen

import certifi
import numpy as np
from astropy.io import fits

ARCHIVE = "https://archive.jive.nl"
EXPERIMENT = "RM012C_170808"
PRODUCT = "rm012c_3_1.IDI44"
URL = f"{ARCHIVE}/exp/{EXPERIMENT}/fits/{PRODUCT}"
PREFIX = 131_072
FIRST, COUNT = 930, 10  # Zero-based UV_DATA rows, ordered by time and baseline.
# Immutable byte ranges from the public pass 3 product. Verify before FITS parsing.
SAMPLE = {
    "prefix": (0, PREFIX, "7e6f242e585371e52aa68458464df9d01b0fe123d08f1148ae9d689d6d3ecc4e"),
    "rows": (822_891_480, 8_847_800, "d5cecd128e80bec05362f1cc5b6ced9d808e0fd9c07e2d387429d63a4cd8686a"),
}

# Each block contains one complete ten-row integration.
DIGESTS = {
    910: "9d4f6488e9a8a2b8c261de8f7d8ff80924361323f98a4ba2f674b3de7803bf32",
    920: "7ae1c311fd0bd83d5eb5ab18657563ddbdab2a2452d87768e88efc2590d1939b",
    FIRST: SAMPLE["rows"][2],
    940: "caecc28720f59e317468dc52c60272f5df4d0db841d5cfcfa914dd365428654e",
    950: "73e2c2964a8a42e07256fc4e8048068027bf89de1ebb6f8e16ac0054cb450977",
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read_range(url, start, size):
    """Fail before reading the body if the remote end ignores the range."""
    end = start + size - 1
    req = Request(url, headers={"Range": f"bytes={start}-{end}", "Accept-Encoding": "identity"})
    with urlopen(req, timeout=90, context=ssl.create_default_context(cafile=certifi.where())) as reply:
        cr = reply.headers.get("Content-Range", "")
        match = re.fullmatch(rf"bytes {start}-{end}/(\d+)", cr)
        require(reply.status == 206 and match and int(match[1]) > end, f"bad range: {cr!r}")
        require(reply.geturl() == url, "unexpected redirect")
        require(reply.headers.get("Content-Encoding", "identity") == "identity", "encoded range")
        data = reply.read(size + 1)
        require(len(data) == size, "range length mismatch")
        return data


def load_block(cache, offline, name, start, size, digest):
    path = cache / f"{PRODUCT}.{name}" if cache else None
    cached = path and path.is_file()
    if cached:
        require(path.stat().st_size == size, f"wrong cache size: {name}")
        data = path.read_bytes()
    else:
        require(not offline, f"missing offline cache: {name}")
        data = read_range(URL, start, size)
    require(hashlib.sha256(data).hexdigest() == digest, f"unexpected SHA-256: {name}")
    if path and not cached:
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("xb") as output:
            output.write(data)
    return data


def row_range(first):
    start, size, _ = SAMPLE["rows"]
    return start + (first - FIRST) // COUNT * size, size, DIGESTS[first]


def load_sample(cache, offline):
    return (
        load_block(cache, offline, "prefix", *SAMPLE["prefix"]),
        load_block(cache, offline, "rows", *row_range(FIRST)),
    )


def split_idi(prefix):
    """Walk the complete tables preceding UV_DATA in these EVN binary-table files."""
    stream = io.BytesIO(prefix)
    primary = fits.Header.fromfile(stream)
    require(primary["SIMPLE"] and primary["NAXIS"] == 0, "unsupported FITS primary")
    while stream.tell() < len(prefix):
        pos = stream.tell()
        h = fits.Header.fromfile(stream)
        require(h["XTENSION"] == "BINTABLE" and h["PCOUNT"] == 0, "unsupported table")
        if h["EXTNAME"] == "UV_DATA":
            return prefix[:pos], h, stream.tell()
        length = h["NAXIS1"] * h["NAXIS2"]
        stream.seek(length + (-length % 2880), 1)
    raise ValueError("UV_DATA not found in prefix")


def sample_hdus(prefix, raw, first=FIRST):
    """Rebase the ten complete rows in memory so Astropy handles FITS types and offsets."""
    tables, h, start = split_idi(prefix)
    require(h["OBSCODE"] == "RM012C" and h["DATE-OBS"] == "2017-08-08", "wrong product")
    require(h["NAXIS2"] >= first + COUNT, "rows out of bounds")
    require(start + first * h["NAXIS1"] == row_range(first)[0], "wrong UV_DATA offset")
    require(len(raw) == COUNT * h["NAXIS1"], "incomplete integration")
    require(
        [h[f"CTYPE{i}"] for i in range(1, 5)] == ["COMPLEX", "STOKES", "FREQ", "BAND"],
        "unsupported FITS axis order",
    )
    require(
        [h[f"MAXIS{i}"] for i in range(1, 7)] == [3, 1, 8192, 9, 1, 1] and h["STK_1"] == -1 and h["NO_STKD"] == 1,
        "expected one RR product",
    )
    h["NAXIS2"] = COUNT
    fragment = tables + h.tostring().encode("ascii") + raw + bytes(-len(raw) % 2880)
    return fits.open(io.BytesIO(fragment), lazy_load_hdus=False)


def integration(hdus, first):
    """Check every auto and cross independently, then compute oriented phase closures."""
    h = hdus["UV_DATA"].header
    uv = hdus["UV_DATA"].data
    for key in ("SOURCE_ID", "FREQID", "DATE", "TIME", "INTTIM"):
        require(np.all(uv[key] == uv[key][0]), f"inconsistent {key}")
    sources = hdus["SOURCE"].data
    selected = sources[sources["SOURCE_ID"] == uv["SOURCE_ID"][0]]
    # The UV_DATA header's OBJECT names the first calibrator even for Mars rows.
    require(len(selected) == 1 and selected["SOURCE"][0] == "MEX", "expected MEX")
    freq = hdus["FREQUENCY"].data
    f = freq[freq["FREQID"] == uv["FREQID"][0]]
    require(len(f) == 1 and np.all(f["SIDEBAND"] == 1), "expected upper sidebands")
    f = f[0]
    nch, nband = h["NO_CHAN"], h["NO_BAND"]
    require((nch, nband) == (8192, 9) and np.all(f["CH_WIDTH"] == h["CHAN_BW"]), "inconsistent channel grid")
    geometry = hdus["ARRAY_GEOMETRY"].data
    stations = dict(zip(map(int, geometry["NOSTA"]), map(str, geometry["ANNAME"])))
    require(stations == {1: "HH", 2: "NT", 3: "UR", 4: "T6"}, "unexpected array")
    pairs = [divmod(int(key), 256) for key in uv["BASELINE"]]
    expected = list(itertools.combinations_with_replacement(sorted(stations), 2))
    require(pairs == expected, "missing, duplicated or out-of-order baseline")

    flux = uv["FLUX"].reshape(COUNT, nband, nch, 3).astype(float)
    require(np.isfinite(flux).all() and (flux[..., 2] > 0).all(), "invalid data or weights")
    z = flux[..., 0] + 1j * flux[..., 1]
    amp = abs(z)
    peaks = amp.reshape(COUNT, -1).argmax(axis=1)
    require(np.all(peaks == peaks[0]), "independent spectral maxima disagree")
    band, chan = divmod(int(peaks[0]), nch)
    median = np.median(amp[:, band], axis=1)
    require(np.all(median > 0), "empty sideband")
    line = dict(zip(pairs, z[:, band, chan]))
    hz = (
        h["REF_FREQ"]
        + f["BANDFREQ"][band]
        + selected["FREQOFF"][0, band]
        + (chan + 1 - h["REF_PIXL"]) * float(f["CH_WIDTH"][band])
    )
    mjd = float(uv["DATE"][0] - 2400000.5 + uv["TIME"][0])
    utc = dt.datetime(1858, 11, 17) + dt.timedelta(days=mjd)
    products = {}
    for i, (a, b) in enumerate(pairs):
        products[f"{stations[a]}-{stations[b]}"] = {
            "amplitude": round(float(abs(line[a, b])), 6),
            "peak_over_band_median": round(float(abs(line[a, b]) / median[i]), 4),
            "phase_deg": round(float(np.angle(line[a, b], deg=True)), 6),
            "weight": round(float(flux[i, band, chan, 2]), 8),
        }
    closure = {}
    for a, b, c in itertools.combinations(sorted(stations), 3):
        triple = line[a, b] * line[b, c] * line[a, c].conjugate()
        closure[f"{stations[a]}-{stations[b]}-{stations[c]}"] = round(float(np.angle(triple, deg=True)), 6)
    report = {
        "url": URL,
        "source": "MEX",
        "correlator": hdus[0].header["CORRELAT"],
        "uv_rows_zero_based_inclusive": [first, first + COUNT - 1],
        "utc": utc.isoformat(timespec="microseconds") + "Z",
        "mjd_utc": mjd,
        "integration_s": round(float(uv["INTTIM"][0]), 9),
        "polarisation": "RR",
        "band_one_based": band + 1,
        "channel_one_based": chan + 1,
        "channel_width_hz": float(f["CH_WIDTH"][band]),
        "frequency_hz": float(hz),
        "amplitude_unit": h["BUNIT"],
        "products": products,
        "closure_deg": closure,
    }
    weights = flux[:, band, :, 2]
    require(np.all(weights == weights[:, :1]), "cannot reduce channel-dependent weights")
    data = {
        f"{stations[a]}{stations[b]}.MEX.sub{band + 1}": (z[i, band].astype("<c8"), weights[i, 0])
        for i, (a, b) in enumerate(pairs)
        if a != b
    }
    return report, data


def export(spectra, records):
    spectra.mkdir(parents=True, exist_ok=False)
    times = np.array([report["mjd_utc"] for report, _ in records], dtype="<f8")
    for name in records[0][1]:
        base = spectra / name
        base.mkdir()
        # Preserve the on-disk ordering of stations and complex signs.
        z, weights = zip(*(sample[name] for _, sample in records))
        np.save(base / "time.npy", times)
        np.save(base / "data.npy", np.array(z, dtype="<c8"))
        np.save(base / "weight.npy", np.array(weights, dtype="<f4"))


def measure(hdus, spectra=None):
    record = integration(hdus, FIRST)
    if spectra:
        export(spectra, [record])
    return record[0]


def summarize(reports):
    base = reports[0]
    for report in reports[1:]:
        for key in ("source", "polarisation", "band_one_based", "channel_width_hz", "integration_s"):
            require(report[key] == base[key], f"changed {key}")
        require(list(report["products"]) == list(base["products"]), "changed station order")
        delta = (report["channel_one_based"] - base["channel_one_based"]) * base["channel_width_hz"]
        require(report["frequency_hz"] == base["frequency_hz"] + delta, "changed channel grid")
    seconds = np.diff([r["mjd_utc"] for r in reports]) * 86400
    require(np.allclose(seconds, base["integration_s"], atol=1e-6, rtol=0), "non-contiguous times")
    frequencies = [r["frequency_hz"] for r in reports]
    return {
        "url": URL,
        "source": base["source"],
        "polarisation": base["polarisation"],
        "band_one_based": base["band_one_based"],
        "channel_width_hz": base["channel_width_hz"],
        "integration_s": base["integration_s"],
        "net_peak_shift_hz": frequencies[-1] - frequencies[0],
        "peak_span_hz": max(frequencies) - min(frequencies),
        "worst_absolute_closure_deg": max(abs(v) for r in reports for v in r["closure_deg"].values()),
        "integrations": [
            {
                "first_uv_row_zero_based": r["uv_rows_zero_based_inclusive"][0],
                "utc": r["utc"],
                "channel_one_based": r["channel_one_based"],
                "frequency_hz": r["frequency_hz"],
                "closure_deg": r["closure_deg"],
                "cross_phase_deg": {k: v["phase_deg"] for k, v in r["products"].items() if k[:2] != k[-2:]},
            }
            for r in reports
        ],
    }


def series(cache, offline, spectra=None):
    prefix = load_block(cache, offline, "prefix", *SAMPLE["prefix"])
    records = []
    for first in sorted(DIGESTS):
        name = "rows" if first == FIRST else f"rows-{first}"
        raw = load_block(cache, offline, name, *row_range(first))
        with sample_hdus(prefix, raw, first) as hdus:
            records.append(integration(hdus, first))
    report = summarize([r for r, _ in records])
    if spectra:
        export(spectra, records)
    return report


# The target catalogue indexes correlated sources, while many tracking projects
# distribute just their calibrators. Keep both types of evidence separate.
CANDIDATES = Path(__file__).resolve().parents[1] / "docs" / "evn" / "candidates.json"
TAP = "https://evn-vo.jive.eu/tap/sync?" + urlencode(
    {
        "REQUEST": "doQuery",
        "LANG": "ADQL",
        "FORMAT": "csv",
        "MAXREC": 100000,
        "QUERY": "SELECT DISTINCT obs_id,target_name FROM evn.main",
    }
)
ALIASES = re.compile(
    r"^(?:MEX|VEX|MRO|TGO|MARS|VENUS|JUICE|JUNO|BEPI|INSIGHT|CASSINI|HUYGENS|"
    r"RADIOASTRON|RASTRON|SMART-?1|ROSETTA|EXOMARS|[MV]\d{3}-\d{4}|V\d{4}$|\d{4}TITAN)",
    re.IGNORECASE,
)


def metadata(url, encoding="utf-8"):
    limit = 4_000_000
    req = Request(url, headers={"Accept-Encoding": "gzip"})
    context = ssl.create_default_context(cafile=certifi.where())
    with urlopen(req, timeout=180, context=context) as response:
        compressed = response.headers.get("Content-Encoding") == "gzip"
        stream = gzip.GzipFile(fileobj=response) if compressed else response
        body = stream.read(limit + 1)
        require(len(body) <= limit, "unexpected metadata size")
    return body.decode(encoding)


def discover(projects, archive, targets):
    keys = set(re.findall(r'arch\.php\?exp=(\w+_\d{6})"', archive))
    require(keys, "no archive keys found")
    codes = {r["code"] for r in projects}
    families = {r["series"] for r in projects}
    rows = list(csv.DictReader(io.StringIO(targets)))
    require(0 < len(rows) < 100000, "missing or truncated TAP catalogue")
    matches = {}
    for row in rows:
        target = row["target_name"]
        if ALIASES.search(target):
            matches.setdefault(row["obs_id"], []).append(target)
    return {
        "archive_keys": len(keys),
        "tap_pairs": len(rows),
        "tap_observations": len({r["obs_id"] for r in rows}),
        "tap_target_matches": {code: sorted(matches[code]) for code in sorted(matches)},
        "known_keys_in_index": sorted(k for k in keys if k.split("_")[0] in codes),
        "known_keys_absent_from_index": sorted(r["key"] for r in projects if r["key"] not in keys),
        "additional_series_candidates": sorted(
            k for k in keys if k.split("_")[0] not in codes and any(k.startswith(series) for series in families)
        ),
    }


def inspect_sources(record, product):
    key = record["key"]
    require(re.fullmatch(r"[A-Z0-9]+_\d{6}", key), "invalid archive key")
    require(record["fits_files"] > 0, "no public FITS link recorded")
    page = metadata(f"{ARCHIVE}/scripts/showfits.php?exp={key}", "latin-1")
    require("Access status: public" in page, "no explicit public access")
    names = re.findall(rf'href="\.\./exp/{key}/fits/([a-z0-9_]+\.IDI\d*)"', page)
    require(names, "no public FITS files found")
    if product:
        require(product in names, "requested product absent from public list")
        names = [product]
    else:
        # At most one prefix per pass, even on projects with many split files.
        by_pass = {}
        for name in names:
            by_pass.setdefault(name.split(".")[0], name)
        names = list(by_pass.values())
    results = {}
    for name in names:
        prefix = read_range(f"{ARCHIVE}/exp/{key}/fits/{name}", 0, PREFIX)
        tables, uv, start = split_idi(prefix)
        require(uv["OBSCODE"] == record["code"], "unexpected observation code")
        with fits.open(io.BytesIO(tables)) as hdus:
            results[name] = {
                "sources": list(map(str, hdus["SOURCE"].data["SOURCE"])),
                "stations": list(map(str, hdus["ARRAY_GEOMETRY"].data["ANNAME"])),
                "uv_start": start,
                "row_bytes": uv["NAXIS1"],
                "rows": uv["NAXIS2"],
            }
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    sample = commands.add_parser("sample", help="measure a pinned 9 MB MEX integration")
    sample.add_argument("--series", action="store_true", help="use five adjacent integrations (44.4 MB)")
    sample.add_argument("--cache", type=Path, help="read or save raw byte ranges here")
    sample.add_argument("--offline", action="store_true", help="require cached ranges")
    sample.add_argument("--spectra", type=Path, help="new directory for six .npy spectra")
    commands.add_parser("search", help="search the EVN index and TAP source catalogue")
    sources = commands.add_parser("sources", help="inspect public FITS source and array tables")
    sources.add_argument("code", type=str.upper, help="observation code, e.g. RM012C")
    sources.add_argument("--product", help="specific public IDI filename, e.g. rm012c_3_1.IDI44")
    args = parser.parse_args()
    if args.action == "sample" and args.series:
        result = series(args.cache, args.offline, args.spectra)
    elif args.action == "sample":
        with sample_hdus(*load_sample(args.cache, args.offline)) as hdus:
            result = measure(hdus, args.spectra)
    else:
        records = json.loads(CANDIDATES.read_text())["experiments"]
        if args.action == "search":
            year = dt.date.today().year
            index = f"{ARCHIVE}/scripts/listarch.php?startYear=1996&endYear={year}"
            result = discover(records, metadata(index, "latin-1"), metadata(TAP))
        else:
            record = next((r for r in records if r["code"] == args.code), None)
            if not record:
                parser.error("observation is absent from candidates.json")
            result = inspect_sources(record, args.product)
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
