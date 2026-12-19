"""Run with python -m unittest discover -s tools -p test_dslwp.py."""

import unittest

from dslwp import verdict


def results(near, far, shift, fx_hz=744.7854):
    peaks = {"near": near, "far": far, "shift": shift}
    return {
        "raw_iq_hz": 744.7839,
        "fx_hz": fx_hz,
        **{name: {"mean_peak_amplitude": peak} for name, peak in peaks.items()},
    }


class Gate(unittest.TestCase):
    def test_public_packet_margin_passes(self):
        self.assertIsNone(verdict(results(19.1, 1.0, 0.9)))

    def test_noise_sized_margins_fail(self):
        # Three noise-only runs differ by tens of percent and can order themselves by chance.
        for near in (1.3, 4.9, float("nan")):
            self.assertIn("control", verdict(results(near, 1.0, 0.9)))
        self.assertIn("control", verdict(results(19.1, 1.0, 4.0)))

    def test_doppler_disagreement_fails(self):
        for fx_hz in (744.7854 + 0.07, float("nan")):
            self.assertIn("Fourier bin", verdict(results(19.1, 1.0, 0.9, fx_hz)))


if __name__ == "__main__":
    unittest.main()
