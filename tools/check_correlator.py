#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy>=1.24"]
# ///
"""Evaluate correlation reports. See docs/CORRELATION-CHECKS.md for assumptions."""

import argparse
import calendar
import hashlib
import itertools
import json
import math
from datetime import datetime
from pathlib import Path

import numpy as np


def require(ok, message):
    if not ok:
        raise ValueError(message)


def number(x):
    require(type(x) in (int, float) and math.isfinite(x), f"expected finite number, got {x!r}")
    return x


def positive(x):
    require(number(x) > 0, f"expected positive value, got {x}")
    return x


def instant(text):
    """Keep all nine digits emitted by the CLI, including for adjacent short integrations."""
    require(text.endswith("Z"), "expected a UTC start ending in Z")
    base, _, ns = text[:-1].partition(".")
    require(len(ns) <= 9 and (not ns or ns.isdigit()), "invalid fractional second")
    dt = datetime.strptime(base + "Z", "%Y-%m-%dT%H:%M:%S%z")
    return calendar.timegm(dt.timetuple()) * 10**9 + int(ns.ljust(9, "0"))


def degrees(rad):
    return abs(math.degrees(math.remainder(rad, math.tau)))


def decode(data):
    return json.loads(data, parse_constant=lambda x: number(float(x)))


def load(path):
    return decode(Path(path).read_bytes())


def detected(row, duration_ns, *, station=False):
    """Reconstruct the fourfold-padded search grid used by tone::detect."""
    # Every 50 ms contributes 100 station samples or one cross product.
    # Missing samples are zero-filled, so the trial count stays unchanged.
    boxes, remainder = divmod(duration_ns, 50_000_000)
    require(not remainder and 20 <= boxes <= 12_000, "expected 1–600 s in multiples of 50 ms")
    samples = boxes * (100 if station else 1)
    cells = 4 * samples
    require(type(row["trials"]) is int and row["trials"] == cells, f"expected {cells} search trials")
    valid = row["valid"]
    require(type(valid) is int and (samples + 1) // 2 <= valid <= samples, "invalid detection coverage")
    raw = number(row["snr"])
    require(raw >= 0, "negative SNR")
    corrected = math.sqrt(max(0, raw * raw - 2 * math.log(cells)))
    require(
        math.isclose(corrected, number(row["corrected_snr"]), abs_tol=1e-6),
        "trial correction disagrees with the recorded raw SNR and cell count",
    )
    return corrected


class Scan:
    """Index by exact geocentric UTC, then by directed pair in station_codes order."""

    def __init__(self, doc, *, shifted=False, far=False):
        self.doc = doc
        self.codes = tuple(doc["station_codes"])
        require(2 <= len(set(self.codes)) == len(self.codes), "expected distinct station codes")
        require(len(doc["polarizations"]) == len(self.codes), "missing polarization metadata")
        require(doc["experiment"] and doc["source"], "missing experiment or source")
        require(bool(doc.get("control_shift")) == shifted, "unexpected or absent control_shift")
        require(doc.get("far_field", False) is far, "unexpected or absent far_field")
        require(doc["sideband"] in ("U", "L"), "invalid sideband")
        self.width = positive(doc["bandwidth_hz"])
        self.edge = positive(doc["edge_hz"])
        self.sign = 1 if doc["sideband"] == "U" else -1
        self.pairs = list(itertools.combinations(self.codes, 2))
        self.rows = {}
        end = None
        for i in doc["integrations"]:
            t = instant(i["start"])
            duration = round(positive(i["seconds"]) * 1e9)
            # Display truncates seconds to nanoseconds. At fractional UTC starts
            # two adjacent row labels may be a nanosecond closer than expected.
            require(
                duration > 0 and (end is None or (duration == self.duration and t + 1 >= end)),
                "overlap, unsorted rows or varying integration length",
            )
            self.duration = duration
            end = t + duration
            delays = dict(zip(self.codes, map(number, i["delays_s"]), strict=True))
            rows = {tuple(b["stations"]): b for b in i["baselines"]}
            require(
                len(rows) == len(i["baselines"]) and set(rows) == set(self.pairs),
                f"missing, repeated or reversed baseline at {i['start']}",
            )
            lines = {x["station"]: x for x in i.get("lines", [])}
            require(len(lines) == len(i.get("lines", [])), "repeated station line")
            self.rows[t] = (rows, lines, delays)
        require(self.rows, "no integrations")

    def match(self, other, *, calibrator=False, short=False, fx=False):
        keys = ["experiment", "station_codes", "polarizations", "zero_clock"]
        require(self.doc.get("no_tropo") == other.doc.get("no_tropo"), "reports disagree on no_tropo")
        if not calibrator:
            keys += ["source", "scan", "spacecraft", "model"]
            for key in (
                "station_clock_s",
                "clock_rate",
                "channels_by_station",
                "vex_sha256",
                "del_sha256",
                "recordings",
            ):
                require(self.doc.get(key) == other.doc.get(key), f"reports disagree on {key}")
        if not (fx or calibrator):
            require(self.doc.get("link") == other.doc.get("link"), "reports use different uplinks or downlinks")
            keys += ["tone_hz", "drift_hz_s"]
        if not fx:
            keys += ["edge_hz", "bandwidth_hz", "sideband"]
        for k in keys:
            require(self.doc[k] == other.doc[k], f"reports disagree on {k}")
        if calibrator:
            require(self.doc["source"] != other.doc["source"], "calibrator must be a different source")
            # A delay transferred between scans needs one schedule, one model and one clock rate.
            # Clock offsets at each start and per-scan delay tables may differ.
            for key in ("model", "vex_sha256", "clock_rate"):
                require(self.doc.get(key) == other.doc.get(key), f"reports disagree on {key}")
        elif not short:
            require(
                self.rows.keys() == other.rows.keys() and self.duration == other.duration,
                "reports cover different integrations",
            )

    def lines(self, t):
        lines = self.rows[t][1]
        require(set(lines) == set(self.codes), "missing station line or unknown station")
        return lines


class Audit:
    def __init__(self, options):
        self.a = options
        self.checks = []

    def record(self, name, status, reason, **details):
        self.checks.append(dict(check=name, status=status, reason=reason, **details))

    def limit(self, name, values, threshold, *, minimum=False, strict=False):
        """Report the worst case, keeping its identity and the total sample count."""
        require(values, f"no measurements for {name}")
        key, value = (min if minimum else max)(values.items(), key=lambda item: item[1])
        value = number(float(value))
        good = value >= threshold if minimum else value < threshold if strict else value <= threshold
        op = ">=" if minimum else "<" if strict else "<="
        self.record(
            name,
            "pass" if good else "failed",
            f"worst value must be {op} {threshold:g}",
            value=value,
            limit=threshold,
            at=str(key),
            count=len(values),
        )

    def check(self, name, function, *inputs):
        if any(not x for x in inputs):
            self.record(name, "untested", "missing input")
            return
        try:
            function(*inputs)
        except (ValueError, KeyError, IndexError, TypeError, OSError, AttributeError, ArithmeticError) as exc:
            self.record(name, "failed", f"invalid input or incompatible reports ({exc})")

    def tone(self, path):
        s = Scan(load(path))
        if not s.doc.get("spacecraft") or s.doc.get("tone_hz") is not None:
            self.record(
                "doppler_prediction", "untested", "use a spacecraft link instead of a fixed test frequency"
            )
        strength, offsets, rates = {}, {}, {}
        for t, (rows, _, _) in s.rows.items():
            lines = s.lines(t)
            for code, line in lines.items():
                sky = positive(line["sky_hz"])
                require(0 < (sky - s.edge) * s.sign < s.width, "predicted line outside recorded band")
                strength[t, code] = detected(line, s.duration, station=True)
                offsets[t, code] = abs(number(line["residual_hz"]))
            for (a, b), v in rows.items():
                strength[t, a, b] = detected(v, s.duration)
                carrier = (lines[a]["sky_hz"] + lines[b]["sky_hz"]) / 2
                rates[t, a, b] = abs(number(v["rate_hz"])) / carrier
        self.limit("corrected_snr", strength, self.a.snr, minimum=True)
        self.limit("line_error_hz", offsets, self.a.line_hz)
        self.limit("fractional_rate", rates, self.a.clock)
        self.closure(s, phase=True)

    def closure(self, s, *, phase):
        name = "phase_closure_deg" if phase else "delay_closure_lags"
        if len(s.codes) < 3:
            self.record(name, "untested", "need at least three stations")
            return
        errors = {}
        for t, (rows, _, _) in s.rows.items():
            for a, b, c in itertools.combinations(s.codes, 3):
                ab, bc, ac = [rows[p] for p in [(a, b), (b, c), (a, c)]]
                if phase:
                    error = degrees(number(ab["phase_rad"]) + number(bc["phase_rad"]) - number(ac["phase_rad"]))
                else:
                    if not all(v.get("fit") for v in (ab, bc, ac)):
                        self.record(name, "untested", "missing a usable FX fringe fit")
                        return
                    x, y, z = [number(v["fit"]["delay_s"]) for v in (ab, bc, ac)]
                    error = abs(x + y - z) * 2 * s.width
                errors[t, a, b, c] = error
        self.limit(name, errors, self.a.phase_deg if phase else self.a.delay_lags)

    def growth(self, path, short_path):
        s, short = Scan(load(path)), Scan(load(short_path))
        s.match(short, short=True)
        ratio, remainder = divmod(s.duration, short.duration)
        require(ratio >= 2 and not remainder, "short integrations must partition each longer one")
        require(len(short.rows) == ratio * len(s.rows), "growth runs must span the same exposure")
        # Validate the short searches too, even though growth uses raw SNR.
        for rows, _, _ in short.rows.values():
            for v in rows.values():
                detected(v, short.duration)
        errors = {}
        for t, (rows, _, _) in s.rows.items():
            times = []
            for expected in range(t, t + s.duration, short.duration):
                match = [x for x in (expected - 1, expected, expected + 1) if x in short.rows]
                require(len(match) == 1, "short exposure outside the longer exposure's time grid")
                times.append(match[0])
            for pair, v in rows.items():
                expected = math.sqrt(ratio) * np.mean([positive(short.rows[u][0][pair]["snr"]) for u in times])
                errors[t, pair] = abs(positive(v["snr"]) / expected - 1)
        self.limit("sqrt_time_relative_error", errors, self.a.growth_fraction)

    def shifted(self, path, wrong_path):
        s, wrong = Scan(load(path)), Scan(load(wrong_path), shifted=True)
        s.match(wrong)
        code, shift = wrong.doc["control_shift"].split("=")
        require(code in s.codes and abs(float(shift)) == 1, "control must shift one station by one second")
        values, unaffected = {}, {}
        for t, (rows, _, delays) in wrong.rows.items():
            require(s.rows[t][2] == delays, "wrong-second control changed the delay model")
            nominal, control = s.lines(t), wrong.lines(t)
            for c in s.codes:
                require(
                    control[c]["sky_hz"] == nominal[c]["sky_hz"], "wrong-second control changed the carrier model"
                )
            for pair, v in rows.items():
                bucket = values if code in pair else unaffected
                bucket[t, pair] = detected(v, wrong.duration)
        self.limit("wrong_second_corrected_snr", values, self.a.snr, strict=True)
        if unaffected:
            self.limit("unshifted_corrected_snr", unaffected, self.a.snr, minimum=True)

    def plane(self, path, plane_path):
        s, far = Scan(load(path)), Scan(load(plane_path), far=True)
        s.match(far)
        errors, strength, motion = {}, {}, []
        for t, (rows, _, delays) in s.rows.items():
            other, _, far_delays = far.rows[t]
            lines = s.lines(t)
            # X_a conj(X_b) gets +nu_a delta_tau_a - nu_b delta_tau_b cycles.
            shifts = {c: positive(lines[c]["sky_hz"]) * (far_delays[c] - delays[c]) for c in s.codes}
            for (a, b), v in rows.items():
                trial = other[a, b]
                strength[t, a, b] = detected(trial, far.duration)
                prediction = math.tau * (shifts[a] - shifts[b])
                motion.append(degrees(prediction))
                errors[t, a, b] = degrees(number(trial["phase_rad"]) - number(v["phase_rad"]) - prediction)
        self.limit("far_field_corrected_snr", strength, self.a.snr, minimum=True)
        if max(motion) <= self.a.phase_deg:
            self.record("far_field_shift_deg", "untested", "predicted wrapped shift is below the tolerance")
            return
        self.limit("far_field_shift_deg", errors, self.a.phase_deg)

    def carrier(self, path, fx_path):
        s, fx = Scan(load(path)), Scan(load(fx_path))
        s.match(fx, fx=True)
        errors = {}
        n = positive(fx.doc["channels"])
        center = fx.edge + fx.sign * fx.width / 2
        for row in fx.doc["integrations"]:
            t = instant(row["start"])
            require(s.rows[t][2] == fx.rows[t][2], "tone and FX used different station delays")
            lines = s.lines(t)
            require("delay_rates_s_s" in row, "regenerate the FX report with station delay_rates_s_s")
            # The FX mixer acts before the FFT. Convert each received tone
            # to its fringe-rotated sky frequency before averaging the pair.
            sky = {}
            for c, rate in zip(fx.codes, map(number, row["delay_rates_s_s"]), strict=True):
                require(rate > -1, "non-increasing station time")
                sky[c] = positive(lines[c]["sky_hz"]) + center * rate / (1 + rate)
            for (a, b), v in s.rows[t][0].items():
                index = round(fx.sign * ((sky[a] + sky[b]) / 2 - fx.edge) * n / fx.width)
                require(0 < index < n, "carrier is outside usable FX bins")
                spectrum = fx.rows[t][0][a, b]["spectrum"]
                require(len(spectrum) == n + 1, "expected N+1 complex bins")
                re, im = map(number, spectrum[index])
                require(re or im, "zero amplitude at predicted FX bin")
                errors[t, a, b] = degrees(fx.sign * math.atan2(im, re) - number(v["phase_rad"]))
        self.limit("tone_fx_phase_deg", errors, self.a.phase_deg)

    def calibrator(self, path, cal_path):
        fx, cal = Scan(load(path)), Scan(load(cal_path))
        fx.match(cal, calibrator=True)
        require(fx.doc["spacecraft"] and not cal.doc["spacecraft"], "need spacecraft FX and continuum calibrator")
        require(fx.doc["channels"] == cal.doc["channels"], "different channel counts")
        offsets, strength = {}, {}
        for scan in (cal, fx):
            for t, (rows, _, _) in scan.rows.items():
                for pair, v in rows.items():
                    if not v.get("fit"):
                        self.record("calibrator_delay_lags", "untested", v.get("fit_error", "missing FX fit"))
                        return
                    strength[scan.doc["source"], t, pair] = number(v["fit"]["snr"])
        self.limit("fx_fit_snr", strength, self.a.fx_snr, minimum=True)
        for pair in fx.pairs:
            reference = np.median([number(rows[pair]["fit"]["delay_s"]) for rows, _, _ in cal.rows.values()])
            for t, (rows, _, _) in fx.rows.items():
                delta = number(rows[pair]["fit"]["delay_s"]) - reference
                offsets[t, pair] = abs(delta) * 2 * fx.width
        self.limit("calibrator_delay_lags", offsets, self.a.delay_lags + self.a.orbit_ns * 2e-9 * fx.width)

    def reference(self, paths):
        seen = {"del": {}, "native": {}}
        snr, delay, phase, strength = {}, {}, {}, {}
        reports = {}

        def register(path):
            data = Path(path).read_bytes()
            digest = hashlib.sha256(data).hexdigest()
            fx = Scan(decode(data))
            require(fx.doc["model"] in seen and not fx.doc.get("spacecraft"), "expected calibrator FX")
            # Keep the header and coverage without retaining each file's spectra.
            fx.doc.pop("integrations")
            reports[digest] = (fx.doc, set(itertools.product(fx.rows, fx.pairs)), fx.duration)
            return digest

        digest = register(self.a.calibrator) if self.a.calibrator else None
        for path in self.a.reference_fx or []:
            register(path)
        inputs = {}
        loose = []
        for path in paths:
            doc = load(path)
            require(
                not (doc.get("control_shift") or doc.get("far_field") or doc.get("spacecraft")),
                "reference must be an unshifted calibrator run",
            )
            model = doc["model"]
            require(model in seen, "expect del or native FX model in comparison")
            if digest and model == reports[digest][0]["model"]:
                require(doc.get("fx_sha256") == digest, "comparison belongs to a different calibrator FX file")
            report = reports.get(doc.get("fx_sha256"))
            if report is None or report[0]["model"] != model:
                loose.append(Path(path).name)
                report = None
            if report:
                header, coverage, duration = report
                for field in (
                    "experiment",
                    "scan",
                    "source",
                    "sideband",
                    "channels",
                    "station_codes",
                    "polarizations",
                    "bandwidth_hz",
                    "edge_hz",
                    "zero_clock",
                ):
                    require(doc[field] == header[field], f"reference differs from calibrator in {field}")
                products = {(instant(r["start"]), tuple(r["stations"])) for r in doc["comparisons"]}
                require(
                    products == coverage and round(doc["seconds"] * 1e9) == duration,
                    "incomplete or unrelated calibrator comparison",
                )

            require(doc["comparisons"], "empty reference comparison")
            for row in doc["comparisons"]:
                key = (
                    doc["experiment"],
                    doc["scan"],
                    doc["source"],
                    doc["frequency"],
                    doc["sideband"],
                    doc["edge_hz"],
                    doc["bandwidth_hz"],
                    doc["channels"],
                    tuple(doc["polarizations"]),
                    tuple(doc["station_codes"]),
                    doc["seconds"],
                    doc["zero_clock"],
                    row["start"],
                    tuple(row["stations"]),
                )
                require(key not in seen[model], "duplicate comparison")
                if report:
                    # A genuine digest can still name a run with different data or clocks.
                    header = report[0]
                    other = inputs.setdefault(key, header)
                    for field in ("vex_sha256", "clock_rate", "station_clock_s"):
                        require(header[field] == other[field], f"FX reports disagree on {field}")
                    for field in ("channels_by_station", "recordings", "rate_hz", "sfxc_delay_correction"):
                        require(header.get(field) == other.get(field), f"FX reports disagree on {field}")
                ref, trial = row["sfxc"], row["doppio"]
                seen[model][key] = ref
                k = (path, row["start"], tuple(row["stations"]))
                strength[k] = min(positive(ref["snr"]), number(trial["snr"]))
                snr[k] = abs(trial["snr"] / ref["snr"] - 1)
                r, t = ref["continuum"], trial["continuum"]
                require(r and t, "unresolved continuum fringe")
                delay[k] = abs(number(r["delay_lags"]) - number(t["delay_lags"]))
                phase[k] = degrees(number(r["phase_rad"]) - number(t["phase_rad"]))
        self.limit("reference_snr", strength, self.a.fx_snr, minimum=True)
        self.limit("reference_relative_snr_error", snr, self.a.snr_fraction)
        self.limit("reference_delay_lags", delay, self.a.delay_lags)
        self.limit("reference_phase_deg", phase, self.a.phase_deg)
        if loose:
            self.record(
                "reference_provenance",
                "untested",
                "no supplied FX report has the SHA-256 and delay model recorded in "
                + ", ".join(loose)
                + "; pass it as --calibrator or --reference-fx",
            )
        else:
            self.record("reference_provenance", "pass", "every comparison names a supplied FX report")
        if not all(seen.values()):
            self.record("reference_models", "untested", "provide both --del-dir and native reference comparisons")
        else:
            require(seen["del"] == seen["native"], "model runs cover different products or SFXC measurements")
            self.record("reference_models", "pass", "two delay models compared on identical SFXC products")

    def tutorial(self, paths):
        # JIVE's public N24L2 print_corfile.py example, first integration only.
        expected = {
            ("U", "R"): (34.949120, 3),
            ("U", "L"): (29.898475, 2),
            ("L", "R"): (56.372927, 2),
            ("L", "L"): (30.391033, 1),
        }
        errors, offsets = {}, {}
        for path in paths:
            s = Scan(load(path))
            d = s.doc
            require(
                (d["experiment"].upper(), d["source"], d["scan"]) == ("N24L2", "J0442-0017", "No0004")
                and s.codes == ("Cm", "De")
                and d["zero_clock"] is True,
                "expected zero-clock N24L2 Cm-De",
            )
            require(
                d["channels"] == 1024
                and s.width == 32e6
                and s.duration == 2_000_000_000
                and s.edge == (1626.49e6 if s.sign == 1 else 1690.49e6),
                "different N24L2 setup",
            )
            pol, other = d["polarizations"]
            key = (d["sideband"], pol)
            require(key in expected and pol == other and key not in errors, "need distinct parallel-hand products")
            row = s.rows[instant("2024-05-23T12:41:47Z")][0]["Cm", "De"]
            require(row["valid_samples"] == 127_998_976, "different N24L2 exposure")
            snr, lag = expected[key]
            errors[key] = abs(number(row["snr"]) / snr - 1)
            offsets[f"{key[0]}-{pol}{pol}"] = {
                "lag": number(row["lag"]),
                "published_lag": lag,
                "snr": row["snr"],
                "published_snr": snr,
                "snr_relative_error": errors[key],
            }
        self.limit("n24l2_relative_snr_error", errors, self.a.snr_fraction)
        self.checks[-1]["products"] = offsets
        lag_errors = {key: abs(row["lag"] - row["published_lag"]) for key, row in offsets.items()}
        self.limit("n24l2_lag_error", lag_errors, 0)
        if len(errors) != len(expected):
            self.record("n24l2_completeness", "untested", "need both parallel hands in both sub-bands")

    def run(self):
        a = self.a
        if a.scope in ("tone", "all"):
            self.check("carrier", self.tone, a.tone)
            self.check("sqrt_time", self.growth, a.tone, a.short_tone)
            self.check("wrong_second", self.shifted, a.tone, a.shifted)
            self.check("far_field", self.plane, a.tone, a.far_field)
        if a.scope == "all":
            self.check("tone_fx_phase", self.carrier, a.tone, a.fx)
            self.check("delay_closure", lambda path: self.closure(Scan(load(path)), phase=False), a.fx)
            self.check("calibrator_delay", self.calibrator, a.fx, a.calibrator)
        if a.scope in ("reference", "all"):
            self.check("reference", self.reference, a.reference)
        if a.scope == "n24l2" or a.n24l2:
            self.check("n24l2", self.tutorial, a.n24l2)
        states = {x["status"] for x in self.checks}
        status = "failed" if "failed" in states else "untested" if "untested" in states else "pass"
        return {"status": status, "settings": vars(a), "checks": self.checks}


def options(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--scope", choices=["all", "tone", "reference", "n24l2"], default="all")
    for key, help_text in [
        ("tone", "near-field tone report"),
        ("short-tone", "same interval divided into shorter integrations"),
        ("shifted", "tone report with a one-second shift at one station"),
        ("far-field", "tone report with plane-wave delays"),
        ("fx", "spacecraft FX report matching the tone epochs"),
        ("calibrator", "FX on the neighbouring calibrator scan"),
    ]:
        p.add_argument("--" + key, metavar="FILE", help=help_text)
    p.add_argument("--reference", action="append", metavar="FILE", help="repeat for both calibrator model runs")
    p.add_argument(
        "--reference-fx",
        action="append",
        metavar="FILE",
        help="calibrator FX report behind a --reference comparison, when it is not --calibrator",
    )
    p.add_argument("--n24l2", action="append", metavar="FILE", help="repeat for four zero-clock tutorial reports")
    for key, default in [
        ("snr", 7.0),
        ("fx-snr", 10.0),
        ("snr-fraction", 0.10),
        ("growth-fraction", 0.25),
        ("line-hz", 0.1),
        ("clock", 1e-12),
        ("phase-deg", 3.0),
        ("delay-lags", 0.1),
        ("orbit-ns", 0.0),
    ]:
        p.add_argument("--" + key, type=float, default=default, help=f"default {default:g}")
    a = p.parse_args(argv)
    for key, value in vars(a).items():
        if isinstance(value, float) and (not math.isfinite(value) or value < 0):
            p.error(f"{key} must be finite and nonnegative")
    return a


if __name__ == "__main__":
    report = Audit(options()).run()
    print(json.dumps(report, indent=2, allow_nan=False))
    raise SystemExit({"pass": 0, "failed": 1, "untested": 2}[report["status"]])
