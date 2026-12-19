#!/usr/bin/env python3
"""Fetch the 2018-06-10 DSLWP-B 435.4 MHz VLBI pair and flight tracking excerpt.

    python3 tools/fetch_dslwp.py ../dslwp
    python3 tools/fetch_dslwp.py ../dslwp --offline

Requires Python 3.9+ and curl. Downloads about 170 MB. Keep the data outside
the checkout. Each .cf32 is 20 s of little-endian complex float32 at 40 kHz.
hit9.txt contains 1,001 one-second Earth-fixed states (Unix UTC, km, km/s).
See https://destevez.net/2018/06/first-results-of-dslwp-b-amateur-vlbi/
"""

import argparse
import hashlib
import io
import os
import struct
import tarfile
import tempfile
from pathlib import Path
from typing import NamedTuple

from n24l2 import fetch, verify

BASE = "https://data.camras.nl/dslwp-b/Package_frame_20180610_"
ORBIT = (
    "https://raw.githubusercontent.com/bg2bhc/dslwp_dev/"
    "423fdfd876746ca4d4d6bdb41b09398f8196ae05/program_tracking_dslwp-b_20180609.txt"
)
ORBIT_OFFSET, ORBIT_SIZE, ORBIT_TOTAL = 2_576_472, 93_093, 16_070_493
ORBIT_SHA = "66db8a0e058bb76252c6de066297a805b1b602725a1b157460ce9cd5753ca10b"
EPOCH = 1528606194


class Packet(NamedTuple):
    stem: str
    fraction: float
    total: int
    prefix: int
    prefix_sha: str
    iq_sha: str


PACKETS = {
    "dwingeloo": Packet(
        "Dwingeloo_B",
        0.8441201875,
        287085642,
        145000000,
        "bd0300b0c45d5802a1e44030fcb257e41313930cf4738f1d91e55cfd672d9c85",
        "cdbaa76440ac72ad3b9da9fd80b7f9912a4108ffb5b8bf97a6738320922ea834",
    ),
    "shahe": Packet(
        "Shahe",
        0.180006125,
        218001882,
        25000000,
        "d189bc0dd0b0093c7cb3e9b8360abfaa6b4be155fd0d8547e1b25ace0e1bb556",
        "1764b8cac684f45d678d38f328beed9c31e3f8994d22e02e1c792982cc646337",
    ),
}


def member(stream, mode, name):
    # Read only the named file. The outer archive is intentionally truncated.
    with tarfile.open(fileobj=stream, mode=mode) as archive:
        for entry in archive:
            if entry.name == name and entry.isfile():
                return archive.extractfile(entry).read()
    raise ValueError(f"missing {name}")


def recording(station, out):
    packet = PACKETS[station]
    stem = f"{packet.stem}_{EPOCH}"
    with tempfile.TemporaryFile() as stream:
        digest = hashlib.sha256()
        for start in range(0, packet.prefix, 25_000_000):
            length = min(packet.prefix - start, 25_000_000)
            block = fetch(BASE + station + ".tar.gz", start, length, packet.total)
            digest.update(block)
            stream.write(block)
        if digest.hexdigest() != packet.prefix_sha:
            raise ValueError(f"archive prefix SHA-256 mismatch for {station}")
        stream.seek(0)
        nested = member(stream, "r|gz", stem + ".tar.bz2")
    # The observer identifies the 435 channel as 435.4 MHz. The metadata's
    # 436 MHz is the frontend tuning, shared with a different output channel.
    raw = member(io.BytesIO(nested), "r:bz2", stem + "_meta_B_435.raw_package")
    if len(raw) != 20 * (171 + 320000):
        raise ValueError(f"invalid packet size for {station}")
    for index in range(20):
        off = index * (171 + 320000)
        h = raw[off : off + 171]
        size = struct.unpack_from(">Q", h, 29)[0]
        seconds, fraction = struct.unpack_from(">Qxd", h, 55)
        rate = struct.unpack_from(">d", h, 85)[0]
        if (size, rate, seconds) != (320000, 40000, EPOCH + index) or abs(fraction - packet.fraction) > 1e-12:
            raise ValueError(f"invalid metadata at {station} frame {index}")
        out.write(raw[off + 171 : off + 171 + size])


def obtain(path, size, digest, offline, station=None):
    if path.exists() or offline:
        verify(path, size, digest)
    else:
        path.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=path.parent) as work:
            scratch = Path(work) / path.name
            with scratch.open("wb") as out:
                if station:
                    recording(station, out)
                else:
                    out.write(fetch(ORBIT, ORBIT_OFFSET, size, ORBIT_TOTAL))
            verify(scratch, size, digest)
            os.link(scratch, path)
    print(f"{digest}  {path}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--offline", action="store_true", help="verify existing files only")
    args = parser.parse_args()
    for station, packet in PACKETS.items():
        obtain(args.directory / f"{station}.cf32", 6400000, packet.iq_sha, args.offline, station)
    obtain(args.directory / "hit9.txt", ORBIT_SIZE, ORBIT_SHA, args.offline)


if __name__ == "__main__":
    main()
