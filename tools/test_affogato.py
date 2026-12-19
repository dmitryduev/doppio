"""Run with python -m unittest discover -s tools -p test_affogato.py."""

import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from affogato import snapshots

START = {
    "type": "start",
    "experiment": "TEST",
    "source": "CAL",
    "scan": "1",
    "backend": "cpu",
    "channels": 16,
    "edge_hz": 8.4e9,
    "bandwidth_hz": 16e6,
    "sideband": "U",
    "seconds": 2,
    "integrations": 2,
}


def integration(completed):
    baseline = {"stations": ["Aa", "Bb"], "snr": 12.5, "lag": 1, "spectrum": [[0.0, 1.0]] * 17}
    return {"type": "integration", "completed": completed, "elapsed_s": 1.0, "baseline": baseline}


class Events(unittest.TestCase):
    def log(self, *lines):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        path = Path(folder.name) / "run.jsonl"
        path.write_text("".join(x if isinstance(x, str) else json.dumps(x) + "\n" for x in lines))
        return path

    def test_an_unusable_line_is_reported_and_the_reader_keeps_going(self):
        for bad in ("\n", "{not json\n", '{"type":"rewind"}\n', "[]\n", json.dumps(dict(START, channels="16")) + "\n"):
            with self.subTest(bad):
                path = self.log(START, integration(1), bad)
                stream = snapshots(path)
                first = next(stream)
                self.assertEqual((first["completed"], first["snr"]), (1, 12.5))
                self.assertIn("unusable event at byte", first["error"])
                # The same generator serves every later status request.
                with path.open("a") as out:
                    out.write(json.dumps(integration(2)) + "\n")
                second = next(stream)
                self.assertEqual((second["completed"], second["fraction"]), (2, 1.0))

    def test_unrenderable_event_preserves_the_last_spectrum(self):
        broken = integration(2)
        broken["baseline"]["spectrum"][0] = None
        huge = dict(integration(2), completed=10**355)
        premature = {"type": "progress", "fraction": 1, "elapsed_s": 0.5}
        for bad in (broken, huge, premature, dict(integration(2), elapsed_s=float("inf"))):
            stream = snapshots(self.log(START, integration(1), bad))
            status = next(stream)
            self.assertEqual(status["completed"], 1)
            self.assertIn("unusable event", status["error"])
            json.dumps(status, allow_nan=False)

    @patch("affogato.MAX_LINE", 512)
    def test_oversized_line_discarded_across_polls(self):
        path = self.log(START, integration(1), "x" * 1024)
        stream = snapshots(path)
        self.assertIn("line limit", next(stream)["error"])
        with path.open("a") as out:
            out.write(json.dumps(integration(2)) + "\n")
        self.assertEqual(next(stream)["completed"], 1)
        with path.open("a") as out:
            out.write(json.dumps(integration(2)) + "\n")
        self.assertEqual(next(stream)["completed"], 2)

    def test_labels_are_bounded_like_the_terminal_view(self):
        hostile = dict(START, experiment="E" * 8_000_000, source="a b\x1b[2J\u2028c", scan=["x"] * 9)
        status = next(snapshots(self.log(hostile, integration(1))))
        self.assertEqual(status["experiment"], "E" * 64)
        self.assertEqual(status["source"], "ab[2Jc")
        self.assertEqual(status["scan"], "")
        self.assertLess(len(json.dumps({k: v for k, v in status.items() if k != "spectrum"})), 1000)


if __name__ == "__main__":
    unittest.main()
