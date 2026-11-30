#!/usr/bin/env python3
"""Find and mask personal data in the files of the repository (third-party fixtures carry some).

    tools/scrub_personal_data.py                   dry run: every occurrence and its replacement
    tools/scrub_personal_data.py --apply           rewrite the files
    tools/scrub_personal_data.py --check           exit 1 if anything would be replaced (CI)
    tools/scrub_personal_data.py --names FILE ...  also mask the names listed in FILE (one per line)
    tools/scrub_personal_data.py --self-test

What is found, in every file git tracks or would track (binary files included; a .gz or .Z file is
also searched inflated, and what is found there has to be masked by hand and compressed again):

    email   an e-mail address
    phone   a telephone number, on a line that says phone/fax/tel or within two lines of an e-mail address
    pi      the value of PI_name in a VEX schedule
    home    the user of a home-directory path (/home/<user>, /Users/<user>)
    handle  a messaging account (`skype account: ...`)
    name    a name of the --names list, under crates/*/tests and crates/*/data only

A replacement has the length of the original: every letter and digit becomes `x`, punctuation stays.
Fixed-width tables keep their columns and binary files (SPK comment areas) their offsets, and a
second run finds nothing. Names cannot be recognised by a pattern, and a list of them in this file
would be the personal data it is meant to remove: the list lives outside the repository. Names that
credit the author of a model, a program or a catalogue are attribution and stay (CONTRIBUTING.md).
"""

import argparse
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

EMAIL = re.compile(rb"[A-Za-z0-9._%+-]+@[A-Za-z0-9-]+(?:\.[A-Za-z0-9-]+)+")
PHONE = re.compile(rb"\(?\+\d{1,3}\)?[ -]?\(?\d[\d ()-]{5,}\d")
PHONE_LINE = re.compile(rb"(?i)phone|fax|\btel\b|during obs")
PI_NAME = re.compile(rb"PI_name\s*=\s*([^;\n]*);")
HOME = re.compile(rb"(?:/home/|/Users/)([A-Za-z0-9_.-]+)")
HANDLE = re.compile(rb"(?i)skype(?: account| id| name)?\s*[:=]\s*(\S+)")
LINE = re.compile(rb"[^\n\0]+")  # the comment area of a DAF file separates its lines with NUL

# not personal: reserved example domains, the SSH user of a git remote, placeholders of docs and tests,
# and the version pin of a GitHub action (`astral-sh/setup-uv@v10.4.0`), which is no address at all
KEEP_EMAIL = re.compile(rb"@example\.(?:org|com|net)$|^git@github\.com$|@v\d+(?:\.\d+)+$")
KEEP_HOME = {b"...", b"u"}
# files where an occurrence is reported and left alone, with the reason
KEPT = {
    "crates/doppio-data/tests/fixtures/daf.json": "segment names of public ESA kernels as SPICE reads them "
    "(a system account, a truncated path); the test compares them with the kernels of the data store",
}
NAME_DIRS = re.compile(r"^crates/[^/]+/(?:tests|data)/")


def mask(text: bytes) -> bytes:
    return re.sub(rb"[A-Za-z0-9]", b"x", text)


def spans(path: str, data: bytes, names: list[bytes]) -> list[tuple[int, int, str]]:
    """(start, end, rule) of every occurrence in one file, sorted, without overlaps."""
    found = []
    lines = [(m.start(), m.end()) for m in LINE.finditer(data)]
    email_lines = set()
    for i, (a, b) in enumerate(lines):
        for m in EMAIL.finditer(data, a, b):
            if not KEEP_EMAIL.search(m.group()):
                found.append((m.start(), m.end(), "email"))
                email_lines.add(i)
    for i, (a, b) in enumerate(lines):
        if PHONE_LINE.search(data, a, b) or email_lines & set(range(i - 2, i + 3)):
            found += [(m.start(), m.end(), "phone") for m in PHONE.finditer(data, a, b)]
    found += [(m.start(1), m.end(1), "pi") for m in PI_NAME.finditer(data)]
    found += [(m.start(1), m.end(1), "home") for m in HOME.finditer(data) if m.group(1) not in KEEP_HOME]
    found += [(m.start(1), m.end(1), "handle") for m in HANDLE.finditer(data)]
    if NAME_DIRS.match(path):
        for name in names:
            found += [(m.start(), m.end(), "name") for m in re.finditer(re.escape(name), data)]
    out = []
    for start, end, rule in sorted(found):
        if out and start < out[-1][1]:  # overlap: extend the earlier span
            out[-1] = (out[-1][0], max(end, out[-1][1]), out[-1][2])
        elif mask(data[start:end]) != data[start:end]:  # not masked already
            out.append((start, end, rule))
    return out


def scrubbed(path: str, data: bytes, names: list[bytes]) -> bytes:
    """The file with every occurrence masked (unchanged for a file of KEPT)."""
    out = bytearray(data)
    if path not in KEPT:
        for start, end, _ in spans(path, data, names):
            out[start:end] = mask(data[start:end])
    return bytes(out)


def inflated(path: str, data: bytes) -> bytes | None:
    """The content of a .gz or .Z file (gzip reads both), None for any other file."""
    if not path.endswith((".gz", ".Z")):
        return None
    return subprocess.run(["gzip", "-dc"], input=data, capture_output=True, check=True).stdout


def tracked() -> list[str]:
    out = subprocess.run(
        ["git", "ls-files", "-z", "--cached", "--others", "--exclude-standard"],
        cwd=ROOT, check=True, capture_output=True,
    ).stdout
    return sorted(p for p in out.decode().split("\0") if p and (ROOT / p).is_file() and not (ROOT / p).is_symlink())


def self_test() -> None:
    # the samples are assembled here so that this file holds nothing the scan would report
    at, plus = b"@", b"+"
    mail = b"jane.roe" + at + b"observatory.nl"
    text = (
        b"     PI_" + b'name = "Jane Roe";\n     PI_email = ' + mail + b";\n"
        b"*    phone:     " + plus + b"31-521-000000\n*    year, doy: 2013, 362\n"
        b"   1234.5  +12 345678 901\0   Jane Roe\0   (" + plus + b"34) 91-0000-000\0   " + mail + b",\0"
        b"   see someone" + at + b"example.org or /home" + b"/jroe/x and /Users" + b"/.../doppio\n"
    )
    found = spans("crates/x/tests/data/a.vex", text, [b"Jane Roe"])
    assert [r for _, _, r in found] == ["pi", "email", "phone", "name", "phone", "email", "home"], found
    out = scrubbed("crates/x/tests/data/a.vex", text, [b"Jane Roe"])
    assert len(out) == len(text) and b"Roe" not in out and b"jroe" not in out and b"observatory" not in out
    assert b'PI_name = "xxxx xxx";' in out and b"+12 345678 901" in out and b"2013, 362" in out
    assert spans("crates/x/tests/data/a.vex", out, [b"Jane Roe"]) == []  # idempotent
    assert spans("docs/a.md", text, [b"Jane Roe"])[3][2] == "phone"  # names only in fixtures
    assert spans(".github/workflows/a.yml", b"uses: astral-sh/setup-uv" + at + b"v10.4.0\n", []) == []  # a version pin
    assert [r for _, _, r in spans("a.vex", b"*sky" + b"pe account: jroe77\n", [])] == ["handle"]
    assert inflated("a.txt.gz", __import__("gzip").compress(text)) == text and inflated("a.txt", text) is None
    print("self-test ok")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--apply", action="store_true", help="rewrite the files")
    ap.add_argument("--check", action="store_true", help="exit 1 if anything would be replaced")
    ap.add_argument("--names", type=Path, help="file with one name per line to mask in fixtures")
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args()
    if args.self_test:
        self_test()
        return 0
    names = [n.strip() for n in args.names.read_bytes().splitlines() if n.strip()] if args.names else []

    replaced = kept = files = 0
    for path in tracked():
        data = (ROOT / path).read_bytes()
        found = spans(path, data, names)
        inner = inflated(path, data)
        for start, end, rule in spans(path, inner, names) if inner and path not in KEPT else []:
            replaced += 1
            line = inner.count(b"\n", 0, start) + 1
            print(f"{path}: inflated line {line}: {rule}: {inner[start:end].decode('latin-1')!r}: mask by hand, compress again")
        if not found:
            continue
        for start, end, rule in found:
            old = data[start:end]
            line = data.count(b"\n", 0, start) + 1
            if path in KEPT:
                kept += 1
                print(f"{path}:{line}: {rule}: {old.decode('latin-1')!r} kept: {KEPT[path]}")
            else:
                replaced += 1
                print(f"{path}:{line}: {rule}: {old.decode('latin-1')!r} -> {mask(old).decode('latin-1')!r}")
        if path not in KEPT:
            files += 1
            if args.apply:
                (ROOT / path).write_bytes(scrubbed(path, data, names))
    verb = "replaced" if args.apply else "to replace"
    print(f"{replaced} occurrences {verb} in {files} files, {kept} kept" + ("" if names else "; no --names list given"))
    return 1 if args.check and replaced else 0


if __name__ == "__main__":
    sys.exit(main())
