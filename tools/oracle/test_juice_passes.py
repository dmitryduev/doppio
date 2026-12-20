"""Controls for the sign, selection and held-out statistics of the plotted tracks."""

import unittest

import numpy as np
from juice_figures import lag_check
from juice_passes import pair, select, slope, solve


class Checks(unittest.TestCase):
    def test_independent_lag_with_missing_data(self):
        t = np.arange(100)
        f = np.random.default_rng(1).normal(size=len(t))
        keep = t % 5 != 0
        (row,) = lag_check({"A": (10, t, f), "B": (12, t[keep] + 3, 5 + 2 * f[keep])})
        self.assertEqual(row["step_lag_s"], 2)
        self.assertEqual(row["lag_s"], 3)
        self.assertEqual(row["n"], keep.sum())
        self.assertAlmostEqual(row["r_peak"], 1.0)

    def test_gaps_and_step(self):
        u = np.delete(np.arange(300) + 0.5, 100)
        f = np.where(u < 210, -2 * u, -2 * u + 2000)
        t, step, keep = select(u + 0.08, f)
        np.testing.assert_array_equal(t, u)
        self.assertEqual(step, 210)
        self.assertFalse(keep[np.abs(t - 100.5) <= 30].any())
        np.testing.assert_allclose(slope(f)[keep & (np.abs(t - step) > 30)], -2)
        with self.assertRaises(ValueError):
            select(u, np.zeros_like(f))
        with self.assertRaises(ValueError):
            select(u, np.where(u < 100, 0, 2000))

    def test_transport_and_held_out(self):
        t = np.arange(2400) + 0.5

        def track(light, derivative, offset, dt):
            tone = 10 - 0.8 * (t - light) + offset + dt * derivative
            return np.array([t, tone, np.full_like(t, light), np.full_like(t, -0.8), derivative])

        a = track(0.30, np.sin(t / 80), 0, 0)
        b = track(0.27, np.cos(t / 80), 0, 0)
        np.testing.assert_allclose(pair(a, b)[1], 0, atol=1e-12)
        a = track(0.30, np.sin(t / 80), 0, -2)
        b = track(0.27, np.cos(t / 80), 1.5, 4)
        b[1, t > 2300] += 0.6
        report = solve({"A": (2300, a), "B": (2300, b)})
        self.assertAlmostEqual(report["time_coefficient_s"]["A"], -2)
        self.assertAlmostEqual(report["time_coefficient_s"]["B"], 4)
        self.assertAlmostEqual(report["intercept_hz"]["B"], 1.5)
        self.assertAlmostEqual(report["fit"]["residual_rms_hz"], 0)
        self.assertAlmostEqual(report["held_out_before_step"]["residual_rms_hz"], 0)
        self.assertAlmostEqual(report["held_out_after_step"]["residual_rms_hz"], 0.6)


if __name__ == "__main__":
    unittest.main()
