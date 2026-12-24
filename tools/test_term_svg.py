"""Run with python -m unittest discover -s tools -p test_term_svg.py."""

import unittest
import xml.etree.ElementTree as ET

from term_svg import BACKGROUND, H, W, color, screen, svg


def text(lines):
    return ["".join(ch for ch, _, _ in line).rstrip() for line in lines]


class Emulator(unittest.TestCase):
    def test_redraw_keeps_only_the_last_frame(self):
        # Two frames of a two-line display: the second moves up and erases what the first drew.
        frame = "\r\x1b[2K 50% {}\r\n\r\x1b[2K snr {}\r\n"
        lines = screen("loading\r\x1b[2Knote\r\n" + frame.format("##", "12.5") + "\x1b[2A" + frame.format("####", "31.2"), 40)
        self.assertEqual(text(lines), ["note", " 50% ####", " snr 31.2"])

    def test_colors_and_erase_to_end_of_line(self):
        lines = screen("\x1b[38;5;222mAB\x1b[0mC\x1b[1;31mD\x1b[0m\rxy\x1b[K\r\n\x1b[38;2;1;2;3mz", 40)
        self.assertEqual(text(lines), ["xy", "z"])
        self.assertEqual(lines[0][0], ("x", None, False))
        self.assertEqual(lines[1][0], ("z", "#010203", False))
        first = screen("\x1b[38;5;222mA\x1b[1;31mD", 40)[0]
        self.assertEqual(first[0], ("A", color(222), False))
        self.assertEqual(first[1], ("D", color(1), True))

    def test_long_lines_wrap_and_trailing_blanks_go(self):
        self.assertEqual(text(screen("abcdef\r\n  \r\n\r\n", 4)), ["abcd", "ef"])

    def test_palette(self):
        self.assertEqual(color(16), "#000000")
        self.assertEqual(color(231), "#ffffff")
        self.assertEqual(color(196), "#ff0000")
        self.assertEqual(color(245), "#8a8a8a")


class Picture(unittest.TestCase):
    def test_grid_blocks_and_escaping(self):
        lines = screen("a<b & c\r\n\x1b[38;5;67m\u2581\u2588\x1b[0m \u2502", 20)
        root = ET.fromstring(svg(lines, 20, "$ doppio fx"))
        ns = "{http://www.w3.org/2000/svg}"
        # One cell of margin on each side, a title row, the two lines, one row below.
        self.assertEqual((root.get("width"), root.get("height")), (str(22 * W), str(5 * H)))
        self.assertEqual(root.find(ns + "rect").get("fill"), BACKGROUND)
        texts = [t.text for t in root.iter(ns + "text")]
        self.assertEqual(texts[:2], ["$ doppio fx", "a<b & c"])
        self.assertEqual(texts[2].strip(), "\u2502")
        # Bars are drawn as rectangles so that neighbors touch: an eighth and a whole cell.
        bars = root.find(ns + "path")
        self.assertEqual(bars.get("fill"), color(67))
        self.assertEqual(bars.get("d"), f"M8.00 {4 * H - 2}.00h8.00v2.00h-8.00zM16.00 {3 * H}.00h8.00v16.00h-8.00z")

    def test_no_title_row_without_a_title(self):
        root = ET.fromstring(svg(screen("ok", 10), 10, None))
        self.assertEqual(root.get("height"), str(3 * H))



class Capture(unittest.TestCase):
    def capture(self, *args):
        import subprocess
        import sys
        import tempfile
        from pathlib import Path

        with tempfile.TemporaryDirectory() as d:
            out = Path(d, "shot.svg")
            out.write_text("original")
            result = subprocess.run(
                [sys.executable, str(Path(__file__).with_name("term_svg.py")), str(out), "--size", "24x4",
                 "--wrap", "--", sys.executable, "-c", *args], capture_output=True
            )
            return result.returncode, out.read_text()

    def test_plain_report_breaks_at_a_word(self):
        status, content = self.capture("print('phase         123456 source')")
        self.assertEqual(status, 0)
        self.assertEqual([e.text for e in ET.fromstring(content).iter() if e.tag.endswith('}text')],
                         ["phase         123456", "              source"])

    def test_failed_command_preserves_the_old_picture(self):
        self.assertEqual(self.capture("raise SystemExit(7)"), (7, "original"))



if __name__ == "__main__":
    unittest.main()
