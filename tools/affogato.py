#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["mcp==1.30.0"]
# ///
"""Read one Doppio FX --events file over MCP stdio or export an offline snapshot."""

import argparse
import json
import math
from pathlib import Path

UI = "ui://affogato/monitor.html"
TEMPLATE = Path(__file__).with_suffix(".html")
MAX_LINE = 16 * 1024 * 1024
LABELS = ("experiment", "source", "scan", "backend", "sideband")


def label(value):
    """The terminal view's bound: at most 64 printable ASCII characters."""
    return "".join(c for c in value if "!" <= c <= "~")[:64] if isinstance(value, str) else ""


def snapshots(path):
    """Keep the latest complete event. The FX writer can still be appending.

    A line this reader cannot use is reported as `error` in every later
    snapshot and skipped. An exception here would end the generator, and
    each later status request would then fail until the server restarts.
    """
    while not path.exists():
        yield {"fraction": 0, "completed": 0}
    if not path.is_file():
        raise ValueError("expected a local JSON Lines file")
    state: dict = {"fraction": 0, "completed": 0}
    discarding = False
    with path.open("rb") as stream:
        while True:
            start = stream.tell()
            line = stream.readline(MAX_LINE)
            if discarding:
                # The tail may arrive in a later poll. Do not parse it as a new event.
                if not line:
                    yield state.copy()
                elif line.endswith(b"\n"):
                    discarding = False
                continue
            if not line.endswith(b"\n"):
                if len(line) == MAX_LINE:
                    state["error"] = f"unusable event at byte {start}: FX event exceeds the line limit"
                    discarding = True
                    continue
                stream.seek(start)
                yield state.copy()
                continue
            try:
                state = apply(state, json.loads(line))
            except (ValueError, KeyError, TypeError, ArithmeticError, RecursionError) as exc:
                state["error"] = f"unusable event at byte {start}: {type(exc).__name__}: {exc}"[:200]


def number(value):
    if type(value) not in (int, float):
        raise TypeError("expected a number")
    if not math.isfinite(value):
        raise ValueError("expected a finite number")
    return value


def apply(state, event):
    """The state after one event. Raises on a malformed or inconsistent event."""
    kind = event["type"]
    if kind == "start":
        state = {key: label(event[key]) for key in LABELS}
        for key in ("channels", "edge_hz", "bandwidth_hz", "seconds", "integrations"):
            state[key] = number(event[key])
        return dict(state, fraction=0, completed=0)
    if kind == "progress":
        fraction = number(event["fraction"])
        if not 0 <= fraction < 1:
            raise ValueError("progress must precede completion")
        return dict(state, fraction=fraction, elapsed_s=number(event["elapsed_s"]))
    if kind != "integration":
        raise ValueError("unknown FX event")
    completed = number(event["completed"])
    if not 1 <= completed <= state["integrations"]:
        raise ValueError("invalid integration count")
    baseline = event["baseline"]
    spectrum = baseline["spectrum"]
    if not 17 <= len(spectrum) == state["channels"] + 1 <= 131073:
        raise ValueError("inconsistent channel count")
    for pair in spectrum:
        if not isinstance(pair, list) or len(pair) != 2:
            raise ValueError("expected a complex pair")
        number(pair[0])
        number(pair[1])
    # Bound the display payload. Preserve the strongest bin per group.
    if len(spectrum) > 2049:
        n = len(spectrum)
        spectrum = [
            max(spectrum[i * n // 2048 : (i + 1) * n // 2048], key=lambda z: math.hypot(*z)) for i in range(2048)
        ]
    return dict(
        state,
        completed=completed,
        fraction=completed / state["integrations"],
        elapsed_s=number(event["elapsed_s"]),
        stations=[label(code) for code in baseline["stations"][:2]],
        snr=number(baseline["snr"]),
        lag=number(baseline["lag"]),
        spectrum=spectrum,
    )


def serve(stream):
    from mcp import types
    from mcp.server.fastmcp import FastMCP

    app = FastMCP("Affogato")

    @app.resource(UI, mime_type="text/html;profile=mcp-app")
    def monitor() -> str:
        return TEMPLATE.read_text(encoding="utf-8")

    @app.tool(
        meta={"ui": {"resourceUri": UI}},
        annotations=types.ToolAnnotations(readOnlyHint=True, openWorldHint=False, destructiveHint=False),
    )
    async def correlation_status() -> types.CallToolResult:
        """Latest progress, real-lag peak and SNR on the last baseline of the selected FX run."""
        status = next(stream)
        spectrum = status.pop("spectrum", [])
        return types.CallToolResult(
            content=[types.TextContent(type="text", text=json.dumps(status, allow_nan=False))],
            structuredContent=status,
            _meta={"spectrum": spectrum},
        )

    app.run(transport="stdio")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("events", type=Path, help="one local Affogato JSONL file")
    parser.add_argument("--html", type=Path, help="save a standalone snapshot and exit")
    args = parser.parse_args()
    stream = snapshots(args.events)
    if args.html:
        if not args.events.is_file():
            parser.error("snapshot requires an existing FX event log")
        data = json.dumps(next(stream), allow_nan=False).replace("<", r"\u003c")
        page = TEMPLATE.read_text(encoding="utf-8")
        with args.html.open("x", encoding="utf-8") as out:
            out.write(page.replace("const snapshot = null;", f"const snapshot = {data};"))
    else:
        serve(stream)


if __name__ == "__main__":
    main()
