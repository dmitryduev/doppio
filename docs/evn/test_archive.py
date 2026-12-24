#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy>=1.24", "astropy>=6", "certifi>=2024.2.2"]
# ///
"""Offline tests. Set EVN_CACHE to include the pinned JIVE integration."""

import itertools
import json
import os
import struct
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import MagicMock, patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from tools import evn_archive as evn
from tools import n24l2


def synthetic():
    pairs = list(itertools.combinations_with_replacement(range(1, 5), 2))
    flux = np.ones((10, 9, 8192, 3), dtype=np.float32)
    flux[..., 1] = 0
    # An oriented non-zero closure on triangles containing HH-NT.
    flux[:, 2, 711, 0] = 9
    flux[1, 2, 711, :2] = [0, 9]
    uv = {
        "BASELINE": [a * 256 + b for a, b in pairs],
        "SOURCE_ID": np.full(10, 7),
        "FREQID": np.full(10, 2),
        "INTTIM": np.ones(10),
        "DATE": np.full(10, 2457973.5),
        "TIME": np.full(10, 0.25),
        "FLUX": flux,
    }
    sources = np.array(
        [(1, "CAL", np.zeros(9)), (7, "MEX", np.zeros(9))],
        dtype=[("SOURCE_ID", "i4"), ("SOURCE", "U3"), ("FREQOFF", "f4", 9)],
    )
    freq = np.array(
        [(2, np.arange(9) * 1e6, np.full(9, 10), np.ones(9))],
        dtype=[("FREQID", "i4"), ("BANDFREQ", "f8", 9), ("CH_WIDTH", "f4", 9), ("SIDEBAND", "i4", 9)],
    )
    return {
        0: SimpleNamespace(header={"CORRELAT": "SFXC"}),
        "UV_DATA": SimpleNamespace(
            data=uv,
            header={
                "REF_FREQ": 8e9,
                "REF_PIXL": 2,
                "NO_CHAN": 8192,
                "NO_BAND": 9,
                "CHAN_BW": 10,
                "BUNIT": "UNCALIB",
                "OBJECT": "CAL",
            },
        ),
        "SOURCE": SimpleNamespace(data=sources),
        "FREQUENCY": SimpleNamespace(data=freq),
        "ARRAY_GEOMETRY": SimpleNamespace(data={"NOSTA": [1, 2, 3, 4], "ANNAME": ["HH", "NT", "UR", "T6"]}),
    }


class TestArchive(unittest.TestCase):
    def test_line_and_closure(self):
        with tempfile.TemporaryDirectory() as path:
            out = Path(path) / "spectra"
            result = evn.measure(synthetic(), out)
            self.assertEqual(result["frequency_hz"], 8_002_007_100)
            self.assertEqual(result["closure_deg"]["HH-NT-T6"], 90)
            self.assertEqual(result["closure_deg"]["NT-UR-T6"], 0)
            self.assertEqual(result["utc"], "2017-08-08T06:00:00.000000Z")
            self.assertEqual(len(list(out.iterdir())), 6)
            z = np.load(out / "HHNT.MEX.sub3" / "data.npy")
            self.assertEqual(z.shape, (1, 8192))
            self.assertEqual(z[0, 711], 9j)

    def test_reject_bad_rows(self):
        for key, value in (("SOURCE_ID", 1), ("TIME", 0.5), ("BASELINE", 258)):
            data = synthetic()
            data["UV_DATA"].data[key][0] = value
            with self.subTest(key=key), self.assertRaises(ValueError):
                evn.measure(data)
        data = synthetic()
        data["UV_DATA"].data["SOURCE_ID"][:] = 1
        with self.assertRaisesRegex(ValueError, "expected MEX"):
            evn.measure(data)
        for component, value in ((2, 0), (0, 99)):
            data = synthetic()
            data["UV_DATA"].data["FLUX"][0, 0, 0, component] = value
            with self.assertRaises(ValueError):
                evn.measure(data)

    def test_no_fallback_to_full_download(self):
        reply = MagicMock()
        reply.__enter__.return_value = reply
        reply.geturl.return_value = evn.URL
        for status, span in ((200, ""), (206, "bytes 1-4/10")):
            reply.status, reply.headers = status, {"Content-Range": span}
            with patch.object(evn, "urlopen", return_value=reply), self.assertRaises(ValueError):
                evn.read_range(evn.URL, 0, 4)
            reply.read.assert_not_called()
        reply.headers = {"Content-Range": "bytes 0-3/10"}
        reply.read.return_value = b"123"
        with patch.object(evn, "urlopen", return_value=reply), self.assertRaises(ValueError):
            evn.read_range(evn.URL, 0, 4)

    def test_offline_and_integrity(self):
        with tempfile.TemporaryDirectory() as path, patch.object(evn, "read_range") as get:
            root = Path(path)
            with self.assertRaisesRegex(ValueError, "missing offline"):
                evn.load_sample(root, True)
            (root / f"{evn.PRODUCT}.prefix").write_bytes(bytes(evn.PREFIX))
            with self.assertRaisesRegex(ValueError, "SHA-256"):
                evn.load_sample(root, True)
            get.assert_not_called()
            bad = root / "n24l2.vex"
            bad.write_bytes(bytes(n24l2.FILES[bad.name][2]))
            with self.assertRaisesRegex(ValueError, "SHA-256"):
                n24l2.obtain(bad, True)

    def test_line_is_too_far_from_the_mars_express_carrier(self):
        # The README's attribution. No Mars orbiter exceeds 40 km/s along the line of sight from Earth.
        hz = json.loads(Path(__file__).with_name("rm012c.json").read_text())["frequency_hz"]
        self.assertGreater(abs(hz / 8_420_432_000 - 1) * 299_792.458, 300)
        self.assertLess(abs(hz / 8_410_654_321 - 1) * 299_792.458, 40)

    def test_discovery(self):
        archive = 'arch.php?exp=EC094E_260101"'
        targets = "obs_id,target_name\nEC094E,JUICE\nABC,J1234+1234\nRM012C,M220-0530\n"
        result = evn.discover([{"code": "EC094A", "key": "EC094A_231019", "series": "EC094"}], archive, targets)
        self.assertEqual(result["additional_series_candidates"], ["EC094E_260101"])
        self.assertEqual(result["tap_target_matches"], {"EC094E": ["JUICE"], "RM012C": ["M220-0530"]})

    def test_series_validation(self):
        base = evn.measure(synthetic())
        next_time = base["mjd_utc"] + base["integration_s"] / 86400
        second = dict(
            base,
            mjd_utc=next_time,
            channel_one_based=base["channel_one_based"] + 1,
            frequency_hz=base["frequency_hz"] + 10,
        )
        self.assertEqual(evn.summarize([base, second])["net_peak_shift_hz"], 10)
        for key, value in (
            ("mjd_utc", base["mjd_utc"]),
            ("channel_width_hz", 1),
            ("frequency_hz", base["frequency_hz"]),
            ("band_one_based", 4),
        ):
            with self.subTest(key=key), self.assertRaises(ValueError):
                evn.summarize([base, {**second, key: value}])
        data = synthetic()
        pairs = data["UV_DATA"].data["BASELINE"]
        pairs[1], pairs[2] = pairs[2], pairs[1]
        with self.assertRaisesRegex(ValueError, "out-of-order"):
            evn.measure(data)

    @unittest.skipUnless(os.environ.get("EVN_SERIES_CACHE"), "no EVN_SERIES_CACHE for five integrations")
    def test_series_and_spectra(self):
        cache = Path(os.environ["EVN_SERIES_CACHE"])
        with tempfile.TemporaryDirectory() as path:
            out = Path(path) / "spectra"
            report = evn.series(cache, True, out)
            reference = Path(__file__).with_name("rm012c-series.json")
            self.assertEqual(report, json.loads(reference.read_text()))
            self.assertEqual(len(list(out.iterdir())), 6)
            for base in sorted(out.iterdir()):
                code = base.name[:2] + "-" + base.name[2:4]
                times = np.load(base / "time.npy")
                data = np.load(base / "data.npy")
                self.assertEqual(data.shape, (5, 8192))
                self.assertTrue(np.all(np.load(base / "weight.npy") > 0))
                for i, r in enumerate(report["integrations"]):
                    peak = np.abs(data[i]).argmax()
                    self.assertEqual(peak + 1, r["channel_one_based"])
                    phase = np.angle(complex(data[i, peak]), deg=True)
                    self.assertAlmostEqual(phase, r["cross_phase_deg"][code], places=5)
                if os.environ.get("DOPPIO_BIN"):
                    cmd = [
                        os.environ["DOPPIO_BIN"],
                        "fringe",
                        str(base),
                        "--vex",
                        str(Path(__file__).with_name("rm012c-window.vex")),
                        "--n-av",
                        "1",
                        "--bandwidth",
                        "250000",
                        "--peak",
                        "poly9",
                        "--json",
                    ]
                    output = subprocess.check_output(cmd, text=True)
                    rows = list(map(json.loads, output.splitlines()))
                    self.assertEqual(len(rows), 5)
                    for t, fit in zip(times, rows):
                        self.assertEqual(fit["scan"], "SAMPLE")
                        self.assertAlmostEqual((t - fit["mjd"]) * 86400, fit["sec"], places=5)
                        self.assertTrue(all(np.isfinite(fit[k]) for k in ("delay", "phase", "snr")))
                        # A strong spectral line leaves the group delay ambiguous.
                        # The lag SNR can exceed seven even when detection is low.
                        self.assertLess(fit["detection"], 7)
                        self.assertTrue(fit["flagged"])
                        self.assertIsNone(fit["phase_connected"])

    @unittest.skipUnless(os.environ.get("EVN_CACHE"), "no EVN_CACHE for the real observation")
    def test_jive_rows(self):
        prefix, raw = evn.load_sample(Path(os.environ["EVN_CACHE"]), True)
        with evn.sample_hdus(prefix, raw) as archive:
            actual = evn.measure(archive)
        self.assertEqual(actual, json.loads(Path(__file__).with_name("rm012c.json").read_text()))
        # Direct big-endian decoding, independent of Astropy's table/axis interpretation.
        for i, label in enumerate(actual["products"]):
            offset = i * 884780
            jd, frac, baseline, freq, source = struct.unpack_from(">ddiii", raw, offset + 12)
            self.assertEqual((freq, source), (1, 2))
            self.assertEqual(jd - 2400000.5 + frac, actual["mjd_utc"])
            ids = ["", "HH", "NT", "UR", "T6"]
            self.assertEqual(label, f"{ids[baseline // 256]}-{ids[baseline % 256]}")
            peak = offset + 44 + 12 * (4 * 8192 + 1595)
            re, im, weight = struct.unpack_from(">fff", raw, peak)
            product = actual["products"][label]
            self.assertAlmostEqual(abs(complex(re, im)), product["amplitude"], places=5)
            self.assertAlmostEqual(weight, product["weight"], places=7)
        with self.assertRaisesRegex(ValueError, "incomplete"):
            evn.sample_hdus(prefix, raw[:-1])


if __name__ == "__main__":
    unittest.main()
