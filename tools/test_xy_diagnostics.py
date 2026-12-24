import cmath
import math
import unittest

from xy_diagnostics import compare, simulate


class Diagnostics(unittest.TestCase):
    def test_ellipse_against_complex_voltage(self):
        for row in simulate():
            for angle, offset in zip([-45, 0, 45], row["offsets_deg"]):
                r = row["axial_ratio"]
                c, s = math.cos(math.radians(angle)), math.sin(math.radians(angle))
                x, y = r * c + 1j * s, -r * s + 1j * c
                self.assertAlmostEqual(offset, math.degrees(cmath.phase(y / x)) - 90)
                self.assertLess(abs(offset), 54)

    def test_projection_is_signed_and_an_unknown_delay_stays_unknown(self):
        base = dict(station="A", band=1, time="t", seconds=1, source="C", method="joint", frequency_hz=5e9,
                    delay_ns=10, phase_deg=170, feed_angle_deg=30, elevation_deg=11)
        tone = dict(base, method="tone", frequency_hz=4.99e9, delay_ns=None, phase_deg=-154)
        for delay, expected in [(10, 0), (None, None)]:
            result, = compare([tone, dict(base, delay_ns=delay)], 30)
            self.assertEqual(result["difference_deg"], expected)
        self.assertFalse(list(compare([tone, dict(base, seconds=60)], 30)))

