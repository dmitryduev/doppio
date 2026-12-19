#!/usr/bin/env python3
"""Fetch SHA-256 pinned scan 4 slices from the public JIVE SFXC workshop.

    python3 tools/n24l2.py ../raw
    python3 tools/n24l2.py ../raw --offline

Requires curl and Python 3.9+. The default downloads about 346 MB. Use --headers-only for the VEX, VIX and
20 Effelsberg frames. The two VDIF files are excerpts, despite retaining the
original basenames. Put them in a dedicated directory outside the checkout.
"""

import argparse
import hashlib
import os
import subprocess
import tempfile
from pathlib import Path

BASE = "https://archive.jive.nl/sfxc-workshop/n24l2/"
FRAME = 8032
CHUNK = 1024 * FRAME
# Local name -> remote bytes, offset, byte count, SHA-256 of the exact excerpt.
FILES = {
    "n24l2.vex": (52700, 0, 52700, "025090b9b4568e1b5f87ec8b6f1c3756c876f056c2d7b0e01cf99912f89364bb"),
    "n24l2.vix": (46394, 0, 46394, "de2296345e2cc1f750c1ae0d8bcc807a553be01061270a752ae44897edc3ed4f"),
    "n24l2_ef_no0004.part": (
        1_587_926_400,
        0,
        20 * FRAME,
        "493819c560c219ee563d19a0e045e13747f818c2cfda72d92105e29d4321a190",
    ),
    "n24l2_cm_no0004.vdif": (
        1_073_717_760,
        38_912 * FRAME,
        21 * CHUNK,
        "5d043af41a5b16644db9acfac48ceb0ca71b415012adaea8ac15bd97788d2faf",
    ),
    "n24l2_de_no0004.vdif": (
        1_073_717_760,
        44_032 * FRAME,
        21 * CHUNK,
        "cf931b6ed9841940b5045583565673093b8fecc97a76072b6c42313127a67e85",
    ),
}


def fetch(url, start, size, total):
    # Disable curlrc, require HTTPS and enforce a hard cap even on ignored ranges.
    end = start + size - 1
    cmd = [
        "curl",
        "--disable",
        "--proto",
        "=https",
        "--fail",
        "--silent",
        "--show-error",
        "--retry",
        "2",
        "--max-time",
        "100",
        "--max-filesize",
        str(size),
        "--write-out",
        "%{http_code} %{size_download}",
    ]
    with tempfile.TemporaryDirectory() as work:
        headers, payload = Path(work) / "headers", Path(work) / "payload"
        cmd += ["--dump-header", str(headers), "--output", str(payload)]
        if size != total:
            cmd += ["--range", f"{start}-{end}"]
        result = subprocess.run(cmd + [url], check=True, text=True, stdout=subprocess.PIPE)
        expected = 206 if size != total else 200
        if result.stdout != f"{expected} {size}" or payload.stat().st_size != size:
            raise ValueError(f"unexpected status or size at offset {start}")
        if size != total:
            lines = headers.read_text("latin-1").lower().splitlines()
            if f"content-range: bytes {start}-{end}/{total}" not in lines:
                raise ValueError(f"unexpected content range at offset {start}")
        return payload.read_bytes()


def verify(path, size, expected):
    if path.stat().st_size != size:
        raise ValueError(f"wrong size for {path}")
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(CHUNK), b""):
            digest.update(block)
    if digest.hexdigest() != expected:
        raise ValueError(f"SHA-256 mismatch for {path}")


def obtain(path, offline):
    total, offset, size, digest = FILES[path.name]
    url = BASE + path.name.removesuffix(".part")
    if path.exists() or offline:
        verify(path, size, digest)
    else:
        path.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=path.parent) as work:
            scratch = Path(work) / path.name
            with scratch.open("wb") as stream:
                for pos in range(0, size, CHUNK):
                    stream.write(fetch(url, offset + pos, min(CHUNK, size - pos), total))
            verify(scratch, size, digest)
            # Publish only complete, verified files and never replace an existing recording.
            os.link(scratch, path)
    print(f"{digest}  {path.name}  {url}  bytes={offset}-{offset + size - 1}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--offline", action="store_true", help="verify existing files only")
    parser.add_argument("--headers-only", action="store_true", help="skip both large VDIF excerpts")
    args = parser.parse_args()
    for name in FILES:
        if not (args.headers_only and name.endswith(".vdif")):
            obtain(args.directory / name, args.offline)


if __name__ == "__main__":
    main()
