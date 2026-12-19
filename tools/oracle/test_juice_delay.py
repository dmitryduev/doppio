"""Offline controls for juice_delay.py, without kernel downloads."""

import unittest

import juice_doppler as jd
import numpy as np
from juice_delay import arrival, summarize


class Checks(unittest.TestCase):
    def test_common_wavefront(self):
        # For radial motion tau = -(x + v*tau)/c. A transverse stationary
        # station records the same event later due to spherical curvature.
        ray = np.array([4000.0, 0.0, 0.0])
        x = np.array([[1000.0, 0.0, 0.0], [0.0, 3000.0, 0.0]])
        v = np.array([[30.0, 0.0, 0.0], [0.0, 0.0, 0.0]])
        np.testing.assert_allclose(arrival(ray, x, v), [-1000 / (jd.C + 30), 1000 / jd.C], rtol=2e-12)

    def test_signed_rate_and_guards(self):
        seconds = 60 * np.arange(len(jd.TIMES))
        effect = -0.4 * seconds / jd.F
        residual = 1e-4 * seconds / jd.F
        result = summarize(residual, effect)
        self.assertAlmostEqual(result["max_abs_error_hz"], 1e-4)
        np.testing.assert_allclose(result["cn_minus_cn_s_hz_min_max"], [-0.4, -0.4])
        for bad in (np.inf, np.nan):
            with self.assertRaises(ValueError):
                summarize(residual, np.full_like(effect, bad))
        for bad in (residual[:-1], residual - 2e-9, 2e-10 * np.sin(seconds / 60)):
            with self.assertRaises(ValueError):
                summarize(bad, effect)


if __name__ == "__main__":
    unittest.main()
