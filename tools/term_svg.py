"""Run a command in a pseudo-terminal and save its final screen as an SVG picture.

    python tools/term_svg.py OUT.svg [--size 110x30] [--title TEXT]... -- COMMAND [ARGS...]

The picture uses the cell grid and colors of `crema --export-svg`, so both kinds of
terminal picture look alike in the documentation. Only the standard library is needed.
The emulator understands what line-oriented programs and `doppio fx --live` write:
carriage return, line feed, cursor up, erase line and SGR colors. Full-screen programs
need a real terminal emulator. The exit status is that of the command.
"""

import argparse
import fcntl
import os
import pty
import re
import struct
import sys
import termios
import textwrap
from html import escape

W, H = 8, 16
BACKGROUND, TEXT, DIM = "#160f0c", "#e6d8c3", "#8c7666"
BLOCKS = "▁▂▃▄▅▆▇█"
BASE = [
    "#160f0c", "#c8553d", "#96b06a", "#c88a3c", "#6a8fb0", "#a8749a", "#6aa8a0", "#e6d8c3",
    "#8c7666", "#e0705a", "#b4cc88", "#ebc897", "#8cb0d0", "#c894b8", "#8cc8c0", "#fff6e6",
]


def color(n):
    """An xterm 256-color index as a hex color."""
    if n < 16:
        return BASE[n]
    if n < 232:
        n -= 16
        return "#" + "".join(f"{(0, 95, 135, 175, 215, 255)[n // d % 6]:02x}" for d in (36, 6, 1))
    return "#" + f"{8 + 10 * (n - 232):02x}" * 3


def run(command, cols, rows):
    pid, fd = pty.fork()
    if pid == 0:
        os.environ.update(TERM="xterm-256color", COLUMNS=str(cols), LINES=str(rows))
        try:
            os.execvp(command[0], command)
        except OSError as e:
            print(f"{command[0]}: {e.strerror}")
            os._exit(127)
    fcntl.ioctl(fd, termios.TIOCSWINSZ, struct.pack("HHHH", rows, cols, 0, 0))
    data = bytearray()
    while True:
        try:
            block = os.read(fd, 65536)
        except OSError:
            break
        if not block:
            break
        data += block
    return data.decode("utf-8", "replace"), os.waitstatus_to_exitcode(os.waitpid(pid, 0)[1])


def screen(text, cols):
    """The lines left on an endless terminal, as lists of (character, color, bold)."""
    lines, row, col, fg, bold = [[]], 0, 0, None, False
    for part in re.split(r"(\x1b\[[0-9;?]*[A-Za-z]|[\r\n])", text):
        if part == "\r":
            col = 0
        elif part == "\n":
            row += 1
            if row == len(lines):
                lines.append([])
        elif part.startswith("\x1b["):
            numbers = [int(n) for n in part[2:-1].split(";") if n.isdigit()]
            if part[-1] == "A":
                row = max(0, row - (numbers[0] if numbers else 1))
            elif part[-1] == "K":
                lines[row] = [] if numbers[:1] == [2] else lines[row][:col]
            elif part[-1] == "m":
                numbers = numbers or [0]
                while numbers:
                    n = numbers.pop(0)
                    if n == 0:
                        fg, bold = None, False
                    elif n == 1:
                        bold = True
                    elif n == 22:
                        bold = False
                    elif n == 39:
                        fg = None
                    elif 30 <= n <= 37 or 90 <= n <= 97:
                        fg = color(n - 30 if n < 90 else n - 82)
                    elif n == 38 and numbers[:1] == [5]:
                        fg = color(numbers[1])
                        numbers = numbers[2:]
                    elif n == 38 and numbers[:1] == [2]:
                        fg = "#" + "".join(f"{v:02x}" for v in numbers[1:4])
                        numbers = numbers[4:]
        else:
            for ch in part:
                if ch < " ":
                    continue
                if col >= cols:
                    row, col = row + 1, 0
                    if row == len(lines):
                        lines.append([])
                line = lines[row]
                line.extend([(" ", None, False)] * (col - len(line)))
                line[col : col + 1] = [(ch, fg, bold)]
                col += 1
    while lines and not "".join(c for c, _, _ in lines[-1]).strip():
        lines.pop()
    return lines


def svg(lines, cols, titles=()):
    """The picture: dim title lines, a blank row, then the screen, with one cell of margin."""
    titles = [titles] if isinstance(titles, str) else list(titles or ())
    top = len(titles) + 1
    cols = max([cols, *map(len, titles)])
    width, height = (cols + 2) * W, (len(lines) + top + 1) * H
    out = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" width="{width}" height="{height}" '
        "font-family=\"'JetBrains Mono','SF Mono',Menlo,Consolas,'DejaVu Sans Mono',monospace\" font-size=\"13\">",
        f'<rect width="{width}" height="{height}" rx="8" fill="{BACKGROUND}"/>',
    ]
    for r, title in enumerate(titles):
        xs = " ".join(str((i + 1) * W) for i in range(len(title)))
        out.append(f'<text x="{xs}" y="{(r + 0.5) * H + 12.16:.2f}" fill="{DIM}" xml:space="preserve">{escape(title)}</text>')
    for r, line in enumerate(lines):
        y, c = (r + top) * H, 0
        while c < len(line):
            ch, fg, bold = line[c]
            end = c
            while end < len(line) and line[end][1:] == (fg, bold) and (line[end][0] in BLOCKS) == (ch in BLOCKS):
                end += 1
            fill, run = fg or TEXT, line[c:end]
            if ch in BLOCKS:
                d = "".join(
                    f"M{(c + i + 1) * W}.00 {y + H - (BLOCKS.index(b) + 1) * 2}.00h{W}.00v{(BLOCKS.index(b) + 1) * 2}.00h-{W}.00z"
                    for i, (b, _, _) in enumerate(run)
                )
                out.append(f'<path fill="{fill}" d="{d}"/>')
            elif "".join(x for x, _, _ in run).strip():
                xs = " ".join(str((c + i + 1) * W) for i in range(len(run)))
                weight = ' font-weight="bold"' if bold else ""
                chars = escape("".join(x for x, _, _ in run))
                out.append(f'<text x="{xs}" y="{y + 12.16:.2f}" fill="{fill}"{weight} xml:space="preserve">{chars}</text>')
            c = end
    return "\n".join(out) + "\n</svg>\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("out")
    parser.add_argument("--size", default="110x30", help="columns x rows of the terminal")
    parser.add_argument("--wrap", action="store_true", help="wrap plain reports at word boundaries")
    parser.add_argument("--title", action="append", help="a dim line above the screen, for example the command (repeatable)")
    argv = sys.argv[1:]
    cut = argv.index("--") if "--" in argv else len(argv)
    args, command = parser.parse_args(argv[:cut]), argv[cut + 1 :]
    if not command:
        parser.error("give the command after --")
    cols, rows = (int(n) for n in args.size.split("x"))
    text, status = run(command, cols, rows)
    if status:
        sys.stderr.write(text)
        sys.exit(status)
    if args.wrap:
        if "\x1b" in text:
            parser.error("--wrap needs a plain report without terminal control sequences")
        wrapper = textwrap.TextWrapper(
            width=cols, subsequent_indent=" " * 14, break_long_words=False, break_on_hyphens=False
        )
        text = "\r\n".join(row for line in text.splitlines() for row in (wrapper.wrap(line) or [""]))
    with open(args.out, "w", encoding="utf-8") as f:
        f.write(svg(screen(text, cols), cols, args.title))


if __name__ == "__main__":
    main()
