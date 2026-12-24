"""Compare raw X-Y measurements in a phaseref --json report. With no file, simulate three feeds."""

import argparse
import json
import math
from collections import defaultdict


def wrap(degrees):
    return (degrees + 180) % 360 - 180


def ellipse(ratio, angle_deg):
    """Y/X phase minus the circular value for an ellipse with a positive quarter turn in Y."""
    c, s = math.cos(math.radians(angle_deg)), math.sin(math.radians(angle_deg))
    # Rotate (r, i) into the receptor frame. Y * conj(X) has imaginary part r.
    return math.degrees(math.atan2((ratio**2 - 1) * c * s, ratio))


def compare(rows, window):
    """Compare each tone or independent product fit to the closest joint fit in the same band."""
    joint = defaultdict(list)
    for r in rows:
        if r["method"] == "joint":
            joint[r["station"], r["band"]].append(r)
    for r in rows:
        if r["method"] == "joint":
            continue
        near = joint[r["station"], r["band"]]
        if not near:
            continue
        other = min(near, key=lambda t: abs(t["seconds"] - r["seconds"]))
        dt = r["seconds"] - other["seconds"]
        if abs(dt) > window:
            continue
        df = r["frequency_hz"] - other["frequency_hz"]
        delay = other["delay_ns"]
        residual = wrap(r["phase_deg"] - other["phase_deg"])
        # Use a measured delay only. A missing slope does not put an off-center line at band center.
        projected = None if df and delay is None else wrap(residual + 360e-9 * df * (delay or 0))
        yield {
            "station": r["station"], "band": r["band"], "time": r["time"],
            "method": r["method"], "source": r["source"], "joint_source": other["source"],
            "dt_s": dt, "df_hz": df, "raw_difference_deg": residual, "difference_deg": projected,
            "feed_angle_deg": r["feed_angle_deg"], "elevation_deg": r["elevation_deg"],
            "delay_difference_ns": None if delay is None or r["delay_ns"] is None else r["delay_ns"] - delay,
        }


def simulate():
    for r in [1.2, 1.5, 2, 2.5, 3]:
        yield {"axial_ratio": r, "offsets_deg": [ellipse(r, a) for a in [-45, 0, 45]]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", nargs="?")
    parser.add_argument("--window", type=float, default=300, help="maximum seconds between measurements")
    args = parser.parse_args()
    if not args.report:
        print(json.dumps(list(simulate()), indent=2))
        return
    if not 0 < args.window < math.inf:
        parser.error("--window must be positive and finite")
    with open(args.report) as stream:
        feeds = json.load(stream).get("feeds")
    if not feeds or "measurements" not in feeds:
        parser.error("need phaseref --json with linear-feed measurements")
    pairs = list(compare(feeds["measurements"], args.window))
    print(json.dumps(pairs, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()

