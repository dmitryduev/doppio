#!/usr/bin/env python3
"""Writes src/papers_data.rs: the numbers of the Papers screen, copied from docs/verification/*.json.

    python3 crates/doppio-tui/assets/make_papers.py          # rewrite src/papers_data.rs
    python3 crates/doppio-tui/assets/make_papers.py --check  # exit 1 if the file is out of date

Nothing here is typed by hand: every constant is a value of gr035_offsets.json or em081c_offsets.json (written by
the examples of doppio-validate), or a difference / an even spacing of such values where the comment says so.
"""
import json
import sys
from pathlib import Path

CRATE = Path(__file__).resolve().parent.parent
DOCS = CRATE.parent.parent / "docs" / "verification"
OUT = CRATE / "src" / "papers_data.rs"


def pair(v):
    return f"[{float(v[0])!r}, {float(v[1])!r}]"


def series(name, doc, rows, arity):
    kind = "(f64, f64, f64)" if arity == 3 else "(f64, f64)"
    body = "".join(f"    ({', '.join(repr(float(x)) for x in row)}),\n" for row in rows)
    return f"/// {doc}\npub const {name}: [{kind}; {len(rows)}] = [\n{body}];\n"


def const(name, doc, value, kind="[f64; 2]"):
    return f"/// {doc}\npub const {name}: {kind} = {value};\n"


def text(name, doc, value):
    return const(name, doc, json.dumps(value, ensure_ascii=False), "&str")


def window_hours(label):
    """'12-29 01:00..14:30 (best)' -> hours since 2013-12-28T00:00 UTC of both ends."""
    day, span = label.split()[:2]
    start, stop = (int(x[:2]) + int(x[3:]) / 60 for x in span.split(".."))
    offset = 24.0 * (int(day[3:]) - 28)
    return offset + start, offset + stop + (24.0 if stop < start else 0.0)


def gr035():
    d = json.loads((DOCS / "gr035_offsets.json").read_text())
    cand = {c["id"]: c for c in d["candidates"]}
    combo = {c["model"]: c for c in d["combinations_against_fig14_best_window"]}
    best = lambda c: next(w for w in c["windows"] if "best" in w["window"])
    obs = next(w for w in d["observed_fig14_digitized"] if "best" in w["window"])
    harmless = combo["scenario-fukushima-de405, ionosphere harmless (phase sign)"]
    group = combo["the same, ionosphere at the group sign"]
    none = combo["the same, no ionosphere in the correlator model"]
    de421 = combo["scenario-fukushima-de421 (phase sign)"]
    de405, cal = best(cand["ephemeris-de405"]), best(cand["calibrator-glo.src"])
    shapiro = best(cand["double-shapiro"])
    predicted = harmless["predicted_best_window_mas"]
    rest = [round(predicted[0] - de405["ra_mas"] - cal["ra_mas"], 4), round(predicted[1] - de405["dec_mas"] - cal["dec_mas"], 4)]
    scenario = cand["scenario-fukushima-de405/no-iono-sign"]
    # hourly means are tagged with the hour of day; the series starts at 18 h on 2013-12-28
    hours = lambda rows: [(h + (0.0 if h >= 18 else 24.0) + 0.5, ra, dec) for h, ra, dec in rows]
    windows = [
        (*window_hours(o["window"]), o["ra_mas"], o["dec_mas"], p["ra_mas"], p["dec_mas"])
        for o, p in zip(d["observed_fig14_digitized"], scenario["windows"])
        if "best" not in o["window"]
    ]
    ref = d["reference"]
    out = [
        "// ---- GR035 (docs/verification/gr035_offsets.json) ----\n",
        text("GR035_TITLE", "`experiment`.", d["experiment"]),
        text("GR035_TRUTH", "`reference`: what the offsets are measured against.", f"{ref['ephemeris']}, {ref['calibrator']}, ESOC orbit"),
        const("GR035_WINDOW_H", "The best-calibrated range of Fig. 14 [hours since 2013-12-28T00:00 UTC].", pair(window_hours(obs["window"]))),
        const("GR035_PUBLISHED", "`observed_fig14_digitized`, best window: mean of the digitized points (RA cos Dec, Dec) [mas].", pair([obs["ra_mas"], obs["dec_mas"]])),
        const("GR035_PUBLISHED_SD", "Its scatter [mas].", pair([obs["sd_ra_mas"], obs["sd_dec_mas"]])),
        const("GR035_PUBLISHED_N", "Number of digitized points (RA, Dec).", f"[{obs['n_ra']}, {obs['n_dec']}]", "[u32; 2]"),
        const("GR035_DE405", "Candidate `ephemeris-de405`, best window [mas].", pair([de405["ra_mas"], de405["dec_mas"]])),
        const("GR035_CALIBRATOR", "Candidate `calibrator-glo.src`, best window [mas].", pair([cal["ra_mas"], cal["dec_mas"]])),
        const("GR035_REST", "`GR035_PREDICTED` minus the two rows above: everything else pypride did differently [mas].", pair(rest)),
        const("GR035_PREDICTED", "Combination 'scenario-fukushima-de405, ionosphere harmless (phase sign)': predicted [mas].", pair(predicted)),
        const("GR035_REMAINDER", "The same: observed minus predicted [mas].", pair(harmless["observed_minus_predicted_mean_mas"])),
        const("GR035_REMAINDER_SD", "The same: point-by-point scatter [mas].", pair(harmless["observed_minus_predicted_sd_mas"])),
        const("GR035_GROUP_PREDICTED", "Combination 'the same, ionosphere at the group sign': predicted [mas].", pair(group["predicted_best_window_mas"])),
        const("GR035_GROUP_REMAINDER", "The same: observed minus predicted [mas].", pair(group["observed_minus_predicted_mean_mas"])),
        const("GR035_NO_IONO_REMAINDER", "Combination 'the same, no ionosphere in the correlator model': observed minus predicted [mas].", pair(none["observed_minus_predicted_mean_mas"])),
        const("GR035_DE421_PREDICTED", "Combination 'scenario-fukushima-de421 (phase sign)': predicted [mas].", pair(de421["predicted_best_window_mas"])),
        const("GR035_DE421_REMAINDER", "The same: observed minus predicted [mas].", pair(de421["observed_minus_predicted_mean_mas"])),
        const("GR035_SHAPIRO", "Candidate `double-shapiro`, best window: mean offset [mas].", pair([shapiro["ra_mas"], shapiro["dec_mas"]])),
        const("GR035_SHAPIRO_SD", "Its scan-to-scan scatter [mas].", pair([shapiro["sd_ra_mas"], shapiro["sd_dec_mas"]])),
        const("GR035_SHAPIRO_RMS_PS", "Its baseline delay rms before and after the best sky offset is removed [ps].", pair([cand["double-shapiro"]["best_window_baseline_rms_ps"][k] for k in ("before_fit", "after_fit")])),
        series("GR035_HOURLY_PREDICTED", "Hourly means of the predicted offset (scenario above): (hours since 2013-12-28T00:00 UTC, RA cos Dec, Dec) [mas].", hours(scenario["hourly_utc_ra_dec_mas"]), 3),
        series("GR035_HOURLY_SHAPIRO", "The same for `double-shapiro`.", hours(cand["double-shapiro"]["hourly_utc_ra_dec_mas"]), 3),
        f"/// The other windows of Fig. 14: (start, stop [hours since 2013-12-28T00:00 UTC], observed RA, Dec, predicted RA, Dec [mas]).\n"
        f"pub const GR035_WINDOWS: [(f64, f64, f64, f64, f64, f64); {len(windows)}] = [\n"
        + "".join(f"    ({', '.join(repr(float(x)) for x in w)}),\n" for w in windows)
        + "];\n",
    ]
    return "\n".join(out)


def em081c():
    d = json.loads((DOCS / "em081c_offsets.json").read_text())
    cause = {c["cause"]: c for c in d["causes"]}
    pub = d["published"]
    mixed = cause["spacecraft on DE405 (ESOC), Earth on DE421"]
    tropo = cause["zenith delay 1 cm too small at every station (1/sin el)"]
    st = d["geometry"]["stations"]
    first, last = min(s["from_h"] for s in st), max(s["until_h"] for s in st)
    n = len(tropo["per_scan_mas"])
    # the scans are evenly spaced; the JSON gives the first and the last epoch of the array
    hours = [first + (last - first) * k / (n - 1) for k in range(n)]
    per_scan = lambda c: [(round(h, 4), v[1]) for h, v in zip(hours, c["per_scan_mas"])]
    fig9 = [(int(k[:2]) + int(k[3:]) / 60, v) for k, v in pub["fig9_peak_dec_mas_by_eye"].items()]
    out = [
        "// ---- EM081c (docs/verification/em081c_offsets.json) ----\n",
        text("EM081C_TITLE", "`experiment`.", d["experiment"]),
        text("EM081C_TRUTH", "`reference`: what the offsets are measured against.", f"{d['reference']['ephemeris']}, {d['reference']['calibrator']}, ESOC orbit"),
        const("EM081C_PUBLISHED", "`published.offset_mas` (Fig. 10, read by eye) [mas].", pair(pub["offset_mas"])),
        const("EM081C_RANGE_H", "`published.best_range_h`: the best-calibrated range of Fig. 10, read by eye [UTC hours].", pair(pub["best_range_h"])),
        const("EM081C_MIXED", "Cause 'spacecraft on DE405 (ESOC), Earth on DE421' [mas].", pair(mixed["offset_mas"])),
        const("EM081C_DE405", "Cause 'DE405 for planets, Earth and spacecraft' [mas].", pair(cause["DE405 for planets, Earth and spacecraft"]["offset_mas"])),
        const("EM081C_DE421", "Cause 'DE421 for planets, Earth and spacecraft' [mas].", pair(cause["DE421 for planets, Earth and spacecraft"]["offset_mas"])),
        const("EM081C_EARTH_SHAPIRO", "Cause 'earth-shapiro' [mas].", pair(cause["earth-shapiro"]["offset_mas"])),
        const("EM081C_SHAPIRO", "Cause 'double-shapiro' [mas].", pair(cause["double-shapiro"]["offset_mas"])),
        const("EM081C_TROPO_CM", "Cause 'zenith delay 1 cm too small at every station (1/sin el)' [mas per cm].", pair(tropo["offset_mas"])),
        series("EM081C_FIG9", "`published.fig9_peak_dec_mas_by_eye`: (UTC hours, Dec [mas]).", fig9, 2),
        series("EM081C_TROPO_SCANS", "Declination offset per spacecraft scan for 1 cm of zenith delay: (UTC hours, Dec [mas]).", per_scan(tropo), 2),
        series("EM081C_MIXED_SCANS", "The same for the mixed ephemeris.", per_scan(mixed), 2),
    ]
    return "\n".join(out)


HEADER = """//! The numbers of the Papers screen.
//!
//! @generated by `assets/make_papers.py` from `docs/verification/gr035_offsets.json` and `em081c_offsets.json`.
//! Do not edit: change the verification experiment, re-run it, then re-run the script. Offsets are measured minus
//! a priori in (RA cos Dec, Dec) [mas].

"""

if __name__ == "__main__":
    new = HEADER + gr035() + "\n" + em081c()
    if "--check" in sys.argv:
        sys.exit(0 if OUT.read_text() == new else f"{OUT} is out of date: run {Path(__file__).name}")
    OUT.write_text(new)
    print(f"wrote {OUT}")
