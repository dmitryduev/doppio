"""Run with python -m unittest discover -s tools -p test_check_correlator.py."""

import hashlib
import itertools
import json
import math
import tempfile
import unittest
from pathlib import Path
from typing import Any

from check_correlator import Audit, detected, options

CODES = ["Aa", "Bb", "Cc"]
NU = 8_400_000_000


def detection(snr, trials):
    return {
        "snr": snr,
        "trials": trials,
        "valid": trials // 4,
        "corrected_snr": math.sqrt(max(0, snr**2 - 2 * math.log(trials))),
    }


def scan(kind):
    seconds = 2 if kind == "short-tone" else 4
    cal = kind == "calibrator"
    far = kind == "far-field"
    wrong = kind == "shifted"
    doc: dict[str, Any] = {
        "experiment": "TEST",
        "source": "CAL" if cal else "OBJ",
        "scan": "2" if cal else "1",
        "model": "native",
        "spacecraft": None if cal else "test",
        "station_codes": CODES,
        "zero_clock": False,
        "vex_sha256": "1" * 64,
        "clock_rate": [None] * 3,
        "station_clock_s": [None] * 3,
        "control_shift": "Aa=1" if wrong else None,
        "far_field": far,
        "tone_hz": None,
        "drift_hz_s": None,
        "sideband": "L",
        "channels": 16,
        "bandwidth_hz": 16e6,
        "edge_hz": NU + 8e6,
        "polarizations": ["L"] * 3,
        "integrations": [],
    }
    for start in range(0, 8, seconds):
        delays = [0.25 / NU if far else 0.0, 0.0, 0.0]
        row: dict[str, Any] = {
            "start": f"2024-01-01T00:00:{start + 10 * cal:02d}Z",
            "seconds": seconds,
            "delays_s": delays,
            "baselines": [],
            "lines": [],
        }
        if kind in ("fx", "calibrator"):
            row["delay_rates_s_s"] = [0.0] * len(CODES)
        for c in CODES:
            row["lines"].append(dict(station=c, sky_hz=NU, residual_hz=0.01, **detection(50, 8000 * seconds)))
        for a, b in itertools.combinations(range(3), 2):
            # The three phases close modulo a full turn. The LSB spectrum has the
            # opposite sign from the sky phase, even on the reversed side of pi.
            phase = (a - b) * 2.9
            snr = 3 if wrong and a == 0 else 10 * math.sqrt(seconds)
            spectrum = [[0.0, 0.0]] * 17
            spectrum[8] = [math.cos(phase), -math.sin(phase)]
            row["baselines"].append(
                dict(
                    stations=[CODES[a], CODES[b]],
                    spectrum=spectrum,
                    rate_hz=0.001,
                    phase_rad=math.remainder(phase + (delays[a] - delays[b]) * NU * math.tau, math.tau),
                    fit={"delay_s": (a - b) * 1e-8, "snr": 17.0},
                    **detection(snr, 80 * seconds),
                )
            )
        doc["integrations"].append(row)
    return doc


def comparison(model):
    d = scan("calibrator")
    d["model"] = model
    d["fx_sha256"] = hashlib.sha256(json.dumps(d).encode()).hexdigest()
    d["seconds"] = 4.0
    d["frequency"] = 0
    d["comparisons"] = []
    for row in d.pop("integrations"):
        for b in row["baselines"]:
            d["comparisons"].append(
                {
                    "start": row["start"],
                    "stations": b["stations"],
                    "sfxc": {"snr": 30, "continuum": {"phase_rad": 3.13, "delay_lags": -2.1}},
                    "doppio": {"snr": 31, "continuum": {"phase_rad": -3.13, "delay_lags": -2.05}},
                }
            )
    return d


class Checks(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.folder = Path(folder.name)
        self.files = {
            name: scan(name) for name in ["tone", "short-tone", "shifted", "far-field", "fx", "calibrator"]
        }
        self.files.update({name: comparison(name) for name in ["native", "del"]})
        # The FX report behind the del comparison; the native one is the calibrator itself.
        self.files["reference-fx"] = dict(scan("calibrator"), model="del")

    def run_checks(self, extra=()):
        argv: list[str] = list(extra)
        for name, data in self.files.items():
            path = self.folder / (name + ".json")
            path.write_text(json.dumps(data), encoding="utf-8")
            option = "reference" if name in ("native", "del") else name.partition(".")[0]
            argv += ["--" + option, str(path)]
        report = Audit(options(argv)).run()
        json.dumps(report, allow_nan=False)
        return report

    def test_every_check_on_synthetic_lower_sideband(self):
        report = self.run_checks()
        self.assertEqual(report["status"], "pass", report)
        self.assertGreaterEqual(len(report["checks"]), 16)

    def test_tone_matches_fringe_rotated_fx_bin(self):
        # Station tones differ by several 1 kHz bins. A source at the selected
        # band's center lands exactly in bin 8 after the FX mixer at every site.
        for sign, band in itertools.product((1, -1), ("full", "inner", "outer")):
            with self.subTest(sign=sign, band=band):
                tone, fx = scan("tone"), scan("fx")
                out = -sign if band == "outer" else sign
                width = 16_000
                edge = NU - out * width / 2
                fx.update(sideband="U" if out == 1 else "L", bandwidth_hz=width, edge_hz=edge)
                tone.update(
                    sideband="U" if sign == 1 else "L",
                    bandwidth_hz=width if band == "full" else 2 * width,
                    edge_hz=edge - sign * 2 * width if band == "outer" else edge,
                )
                for i, row in enumerate(fx["integrations"]):
                    rates = [(-1) ** i * r for r in (2.5e-7, 5e-7, 7.5e-7)]
                    row["delay_rates_s_s"] = rates
                    for line, rate in zip(tone["integrations"][i]["lines"], rates, strict=True):
                        line["sky_hz"] = NU / (1 + rate)
                    for baseline in row["baselines"]:
                        baseline["spectrum"][8][1] *= -out
                paths = [self.folder / "tone.json", self.folder / "fx.json"]
                for path, data in zip(paths, (tone, fx), strict=True):
                    path.write_text(json.dumps(data), encoding="utf-8")
                audit = Audit(options([]))
                audit.carrier(*paths)
                self.assertEqual(audit.checks[0]["status"], "pass", audit.checks)

    def test_tone_fx_requires_one_rate_per_station(self):
        row = self.files["fx"]["integrations"][0]
        for rates in (None, [0.0, 0.0], [0.0, 0.0, -1.0]):
            with self.subTest(rates=rates):
                if rates is None:
                    row.pop("delay_rates_s_s")
                else:
                    row["delay_rates_s_s"] = rates
                report = self.run_checks()
                self.assertIn("tone_fx_phase", [c["check"] for c in report["checks"] if c["status"] == "failed"])

    def test_missing_inputs_and_fits_are_untested(self):
        self.files["fx"]["integrations"][0]["baselines"][0].pop("fit")
        self.assertEqual(self.run_checks()["status"], "untested")
        self.files = {"native": comparison("native")}
        self.assertEqual(self.run_checks(["--scope", "reference"])["status"], "untested")
        self.files.clear()
        self.assertEqual(self.run_checks()["status"], "untested")

    def test_control_and_science_failures(self):
        cases = [
            ("tone", "lines", {"residual_hz": 2.0}, "line_error_hz"),
            ("tone", "lines", {"trials": 1}, "carrier"),
            ("tone", "baselines", {"rate_hz": 0.02}, "fractional_rate"),
            ("tone", "baselines", {"phase_rad": 1.0}, "phase_closure_deg"),
            ("tone", "baselines", detection(7.5, 320), "corrected_snr"),
            ("short-tone", "baselines", detection(50, 160), "sqrt_time_relative_error"),
            ("shifted", "baselines", detection(13, 320), "wrong_second_corrected_snr"),
            ("far-field", "baselines", {"phase_rad": 1.0}, "far_field_shift_deg"),
            ("fx", "baselines", {"fit": {"snr": 15, "delay_s": 0.001}}, "delay_closure_lags"),
            ("calibrator", "baselines", {"fit": {"snr": 15, "delay_s": 0.001}}, "calibrator_delay_lags"),
            ("fx", "baselines", {"spectrum": [[1.0, 0.0]] * 17}, "tone_fx_phase_deg"),
        ]
        for name, table, change, key in cases:
            with self.subTest(key):
                self.files[name]["integrations"][0][table][0].update(change)
                report = self.run_checks()
                self.assertIn(key, [x["check"] for x in report["checks"] if x["status"] == "failed"])
                self.files[name] = scan(name)

    def test_mismatched_delay_models(self):
        self.files["fx"]["integrations"][0]["delays_s"][0] += 1.0e-9
        self.files["calibrator"]["no_tropo"] = True
        report = self.run_checks()
        failed = [c["check"] for c in report["checks"] if c["status"] == "failed"]
        self.assertIn("tone_fx_phase", failed)
        self.assertIn("calibrator_delay", failed)
        for key, value in [("vex_sha256", "0" * 64), ("clock_rate", [1e-13, None, None]), ("model", "del")]:
            with self.subTest(key):
                self.files["calibrator"] = dict(scan("calibrator"), **{key: value})
                report = self.run_checks()
                self.assertIn("calibrator_delay", [c["check"] for c in report["checks"] if c["status"] == "failed"])

    def test_wrong_second_must_preserve_the_other_pair_and_models(self):
        row = self.files["shifted"]["integrations"][0]
        unaffected = row["baselines"][2]
        unaffected.update(detection(3, 320))
        self.assertEqual(self.run_checks()["status"], "failed")
        unaffected.update(detection(20, 320))
        row["lines"][0]["sky_hz"] += 1.0
        self.assertEqual(self.run_checks()["status"], "failed")

    def test_comparisons_without_their_fx_reports_are_untested(self):
        def provenance(report):
            return {c["check"]: c["status"] for c in report["checks"]}.get("reference_provenance")

        self.assertEqual(provenance(self.run_checks()), "pass")
        del self.files["reference-fx"]
        report = self.run_checks()
        self.assertEqual((report["status"], provenance(report)), ("untested", "untested"))
        # A digest alone proves nothing without the file it names.
        self.files = {name: comparison(name) for name in ["native", "del"]}
        for name in self.files:
            self.files[name]["fx_sha256"] = "0" * 64
        report = self.run_checks(["--scope", "reference"])
        self.assertEqual((report["status"], provenance(report)), ("untested", "untested"))
        # A report of the other delay model cannot vouch for a comparison.
        self.files["reference-fx"] = dict(scan("calibrator"), model="native")
        self.files["del"]["fx_sha256"] = comparison("native")["fx_sha256"]
        self.assertEqual(provenance(self.run_checks(["--scope", "reference"])), "untested")

    def test_single_trial_without_coverage_fails(self):
        row = self.files["tone"]["integrations"][0]["baselines"][0]
        row.update(snr=7.5, trials=1, corrected_snr=7.5)
        del row["valid"]
        report = self.run_checks()
        self.assertIn("carrier", [c["check"] for c in report["checks"] if c["status"] == "failed"])

    def test_trial_count_must_match_exposure(self):
        # At raw SNR 7.5, four trials would pass. A 4 s station search
        # actually has 32,000 trials and falls below the threshold.
        for name, table, change, check in [
            ("tone", "lines", detection(7.5, 4), "carrier"),
            ("tone", "lines", {"valid": 7999.5}, "carrier"),
            ("tone", "baselines", detection(20, 160), "carrier"),
            ("short-tone", "baselines", detection(10 * math.sqrt(2), 80), "sqrt_time"),
            ("shifted", "baselines", detection(3, 160), "wrong_second"),
            ("far-field", "baselines", detection(20, 160), "far_field"),
        ]:
            with self.subTest(name=name, table=table, change=change):
                self.files[name] = scan(name)
                self.files[name]["integrations"][0][table][0].update(change)
                report = self.run_checks()
                self.assertIn(check, [c["check"] for c in report["checks"] if c["status"] == "failed"])
                self.files[name] = scan(name)

    def test_fractional_exposure_keeps_full_search_grid(self):
        # At 1.05 s the 20 Hz baseline has 21 samples, with at least 11 valid.
        duration = 1_050_000_000
        for station, samples in [(True, 2100), (False, 21)]:
            row = detection(10, 4 * samples)
            row["valid"] = (samples + 1) // 2
            self.assertEqual(detected(row, duration, station=station), row["corrected_snr"])
            row["valid"] -= 1
            with self.assertRaises(ValueError):
                detected(row, duration, station=station)

    def test_genuine_hash_does_not_excuse_different_reference_inputs(self):
        for field, value in [("vex_sha256", "2" * 64), ("clock_rate", [1e-11, None, None]), ("scan", "3")]:
            with self.subTest(field=field):
                fx = dict(scan("calibrator"), model="del", **{field: value})
                self.files["reference-fx"] = fx
                self.files["del"]["fx_sha256"] = hashlib.sha256(json.dumps(fx).encode()).hexdigest()
                report = self.run_checks(["--scope", "reference"])
                self.assertEqual(report["status"], "failed")
                self.assertIn(field, report["checks"][-1]["reason"])

    def test_stale_reference_for_same_calibrator_scan_fails(self):
        self.files["calibrator"]["integrations"][0]["baselines"][0]["spectrum"][8][0] *= 0.5
        report = self.run_checks()
        self.assertIn("reference", [c["check"] for c in report["checks"] if c["status"] == "failed"])

    def test_unrelated_or_unpaired_comparisons_fail(self):
        self.files["native"]["comparisons"][0]["sfxc"]["snr"] = 31
        self.assertEqual(self.run_checks()["status"], "failed")
        self.files["native"] = comparison("native")
        self.files["native"]["comparisons"][0]["doppio"]["continuum"]["delay_lags"] = 0.0
        self.assertEqual(self.run_checks()["status"], "failed")
        self.files["native"] = comparison("native")
        self.files["native"]["comparisons"].pop()
        self.assertEqual(self.run_checks()["status"], "failed")

    def test_timing_tolerance_is_one_nanosecond(self):
        row = self.files["short-tone"]["integrations"][1]
        row["start"] = "2024-01-01T00:00:01.999999999Z"
        self.assertEqual(self.run_checks()["status"], "pass")
        row["start"] = "2024-01-01T00:00:01.999999998Z"
        self.assertEqual(self.run_checks()["status"], "failed")

    def test_zero_clock_tutorial_requires_all_hands(self):
        self.files.clear()
        products = [("U", "R", 35, 3), ("L", "R", 56, 2), ("U", "L", 30, 2), ("L", "L", 30, 1)]
        for i, (side, hand, snr, lag) in enumerate(products):
            d: dict[str, Any] = {
                "experiment": "N24L2",
                "scan": "No0004",
                "source": "J0442-0017",
                "zero_clock": True,
                "station_codes": ["Cm", "De"],
                "polarizations": [hand, hand],
                "sideband": side,
                "channels": 1024,
                "bandwidth_hz": 32e6,
                "edge_hz": 1626.49e6 if side == "U" else 1690.49e6,
                "integrations": [
                    {
                        "start": "2024-05-23T12:41:47Z",
                        "seconds": 2,
                        "delays_s": [0.0, 0.0],
                        "baselines": [
                            {"stations": ["Cm", "De"], "lag": lag, "snr": snr, "valid_samples": 127998976}
                        ],
                    }
                ],
            }
            self.files[f"n24l2.{i}"] = d
        self.assertEqual(self.run_checks(["--scope", "n24l2"])["status"], "pass")
        self.files["n24l2.1"]["integrations"][0]["baselines"][0]["lag"] += 1
        self.assertEqual(self.run_checks(["--scope", "n24l2"])["status"], "failed")
        self.files.pop("n24l2.1")
        self.assertEqual(self.run_checks(["--scope", "n24l2"])["status"], "untested")
        self.files["n24l2.3"]["integrations"][0]["baselines"][0]["snr"] = 45
        self.assertEqual(self.run_checks(["--scope", "n24l2"])["status"], "failed")
