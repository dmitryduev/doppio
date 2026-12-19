"""Offline controls for juice_doppler.py. Use the same dependencies as the oracle."""

import tempfile
import unittest
from pathlib import Path

import numpy as np
from juice_doppler import PINS, SITES, TIMES, compare, verify


class Checks(unittest.TestCase):
    def test_invalid_kernel(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)
            for name in PINS:
                (p / name).write_bytes(b"download interrupted")
            with self.assertRaisesRegex(ValueError, "SHA-256"):
                verify(p)

    def test_grid_and_residuals(self):
        a = np.zeros((len(TIMES), len(SITES)))
        self.assertEqual(a.shape, (151, 3))
        self.assertEqual(TIMES[-1], "2024-08-03T21:30:00")
        self.assertEqual(compare(a, a + 0.0005, 0.001)["max_abs_hz"], 0.0005)
        with self.assertRaisesRegex(ValueError, "incomplete"):
            compare(a[:-1], a[:-1], 0.001)
        for bad in (np.nan, np.inf, -0.0011):
            b = a.copy()
            b[-1, -1] = bad
            with self.assertRaises(ValueError):
                compare(a, b, 0.001)

    def test_swapped_planets_fail_the_differential_check(self):
        # Each absolute residual fits the 1 mHz budget. Swapping the sign of the
        # ephemeris change must still trip the tighter differential comparison.
        a = np.zeros((len(TIMES), len(SITES)))
        b = a + 0.0005
        compare(a, b, 1e-3)
        with self.assertRaises(ValueError):
            compare(b - a, a - b, 5e-5)


if __name__ == "__main__":
    unittest.main()
