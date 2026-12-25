#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["mcp==1.30.0"]
# ///
"""Inspect one local crema --export-view file in an MCP App or an offline HTML page."""

import argparse
from array import array
from base64 import b64encode
import json
import math
import os
from pathlib import Path
import stat
import sys

TEMPLATE = Path(__file__).with_name("image_view.html")
UI = "ui://crema/image.html"
LIMIT = 32 * 1024 * 1024
DIRTY = {"DIRTY", "DIRTY BEAM"}
RESTORED = DIRTY | {"RESTORED", "MODEL", "RESIDUAL"}


def number(value):
    if type(value) not in (float, int) or abs(value) > 3.4e38 or not math.isfinite(value):
        raise ValueError("expected a finite number in single-precision range")
    return value


def label(value):
    if not isinstance(value, str) or len(value) > 1024:
        raise ValueError("expected a short label")
    return "".join(c if c.isprintable() else " " for c in value)


def numbers(values, n):
    if not isinstance(values, list) or len(values) != n:
        raise ValueError(f"expected {n} numbers")
    return [number(v) for v in values]


def load(path):
    """Read once from a bounded, regular file. Tools have no path arguments."""
    flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0) | getattr(os, "O_NONBLOCK", 0)
    if path.is_symlink():
        raise ValueError("choose a regular file")
    with os.fdopen(os.open(path, flags), "rb") as handle:
        attrs = os.fstat(handle.fileno())
        if not stat.S_ISREG(attrs.st_mode) or attrs.st_size > LIMIT:
            raise ValueError("choose a regular file under 32 MiB")
        raw = handle.read(LIMIT + 1)
    if len(raw) > LIMIT:
        raise ValueError("file exceeds 32 MiB")
    data = json.loads(raw)
    if not isinstance(data, dict) or data.get("schema") != "doppio.image.v1":
        raise ValueError("expected a crema --export-view file")
    n = data["npix"]
    if type(n) is not int or not 8 <= n <= 512 or number(data["cell_mas"]) <= 0:
        raise ValueError("invalid image size or pixel scale")
    sky = data["map"]
    algorithm = sky["algorithm"]
    if algorithm not in ("dirty", "clean", "rml"):
        raise ValueError("unknown imaging algorithm")
    stats = {"algorithm": algorithm, "peak": number(sky["peak"]), "rms": number(sky["rms"])}
    stats["beam"] = None if sky["beam"] is None else numbers(sky["beam"], 3)
    if algorithm != "dirty":
        for key in ("model_flux", "residual_rms", "iterations"):
            stats[key] = number(sky[key])
        for key in ("converged", "self_cal"):
            if type(sky[key]) is not bool:
                raise ValueError("expected a boolean flag")
            stats[key] = sky[key]
    fit = data["fit"]
    if fit is not None:
        clean = {k: number(fit[k]) for k in ("east_mas", "north_mas", "chi2_reduced", "flux")}
        clean.update({k: label(fit[k]) for k in ("ra", "dec", "frame")})
        clean["fisher_mas"] = numbers(fit["fisher_mas"], 2)
        clean["bootstrap_mas"] = None if fit["bootstrap_mas"] is None else numbers(fit["bootstrap_mas"], 2)
        if type(fit["ambiguous"]) is not bool:
            raise ValueError("expected an ambiguity flag")
        clean["ambiguous"] = fit["ambiguous"]
        fit = clean
    if not isinstance(data["warnings"], list) or len(data["warnings"]) > 64:
        raise ValueError("expected a list of warnings")
    # Every offset and coordinate hangs on this calibrator. Say so in words, also when the
    # snapshot names none, because a text-only host sees nothing but this report.
    reference = data.get("relative_to")
    if reference is None:
        relative_to = "reference not recorded"
    else:
        name, ra, dec, frame = (label(reference[k]) for k in ("name", "ra", "dec", "frame"))
        relative_to = f"calibrator {name}, taken to be at {ra} {dec} ({frame})"
    info = {k: number(data[k]) for k in ("npix", "cell_mas", "visibilities", "antennas", "scans", "frequency_ghz")}
    info.update(source=label(data["source"]), epoch=label(data["epoch"]), map=stats, relative_to=relative_to, fit=fit)
    info["warnings"] = [label(v) for v in data["warnings"]]
    expected = DIRTY if algorithm == "dirty" else RESTORED
    if not isinstance(data["planes"], dict) or data["planes"].keys() != expected:
        raise ValueError("missing or unexpected image plane")
    encoded = {}
    for name, values in data["planes"].items():
        floats = array("f", numbers(values, n * n))
        if sys.byteorder != "little":
            floats.byteswap()
        encoded[name] = b64encode(floats).decode("ascii")
    return info, encoded


def export(path, info, planes):
    payload = json.dumps({"info": info, "planes": planes}, allow_nan=False).replace("<", r"\u003c")
    page = TEMPLATE.read_text(encoding="utf-8")
    # An export includes every pixel. Set permissions when creating the file
    # so another user cannot read it before a subsequent chmod.
    def private(name, flags):
        return os.open(name, flags, 0o600)

    with open(path, "x", encoding="utf-8", opener=private) as out:
        out.write(page.replace("const snapshot = null;", f"const snapshot = {payload};"))


def serve(info, planes):
    from mcp import types
    from mcp.server.fastmcp import FastMCP

    app = FastMCP("Crema image")
    template = TEMPLATE.read_text(encoding="utf-8")

    @app.resource(UI, mime_type="text/html;profile=mcp-app")
    def viewer() -> str:
        return template

    @app.tool(
        meta={"ui": {"resourceUri": UI}},
        annotations=types.ToolAnnotations(readOnlyHint=True, openWorldHint=False, destructiveHint=False),
    )
    async def inspect_image() -> types.CallToolResult:
        """Show the preselected field and statistical point fit on the original visibilities.

        The position and offsets are relative to the calibrator in `relative_to`: name it, or
        that it is not recorded, and the warnings whenever you quote them.
        Offsets are east and north in mas, fluxes in Jy, map intensities in Jy/beam.
        Beam major and minor FWHM are in mas and position angle in degrees.
        """
        return types.CallToolResult(
            content=[types.TextContent(type="text", text=json.dumps(info, allow_nan=False))],
            structuredContent=info,
            _meta={"planes": planes},
        )

    app.run(transport="stdio")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("view", type=Path, help="one crema --export-view file")
    parser.add_argument("--html", type=Path, help="save an offline viewer and exit")
    args = parser.parse_args()
    try:
        data = load(args.view)
        if args.html:
            export(args.html, *data)
        else:
            serve(*data)
    except (OSError, ValueError, TypeError, KeyError, RecursionError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
