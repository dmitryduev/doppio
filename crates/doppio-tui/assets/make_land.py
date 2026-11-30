#!/usr/bin/env python3
"""Builds assets/land.bin, the land mask of the globe, from assets/coast110.bin. Run from the crate root.

The coastline table is a set of polylines, some of them chains of islands, so polygons cannot be filled directly.
Instead the coastlines are rasterised on a 0.5 deg equirectangular grid and the oceans are flood-filled from seed
points; what the flood does not reach is land. Seas that the rasterised coast cuts off from the oceans get their
own seeds. Output: 360 rows (north to south) of 720 bits (west to east), most significant bit first.

`--show` prints the mask as text instead of writing it.
"""
import struct
import sys

W, H = 720, 360
# (lon, lat) of open water: the oceans, then every sea the 0.5 deg coast closes off.
SEEDS = [
    (-150, 0), (-30, 0), (80, -20), (0, 88), (0, -60), (-140, 40), (160, 30),
    (18, 35), (5, 38), (25, 34), (34, 43.5), (38, 20), (52, 26.5), (19, 57), (20, 61.5), (3, 56),
    (-85, 60), (-80.5, 53), (-90, 25), (-75, 15), (-60, 72), (-70, 62),
    (135, 39), (115, 12), (150, 55), (-175, 58), (122, 35), (110, -5), (125, -5), (122, 3), (119.5, 8),
    (130, -12), (90, 15), (62, 15), (40, -20), (50.5, 41), (58, 75), (130, 75), (170, 71), (-100, 73.2),
    (139, -10), (-110, 24.5), (100.5, 10), (145, 38), (36, 66), (-63, 46.5), (106, 20), (127, 0), (120, -9.5),
]


def cell(lon, lat):
    return int((lon + 180) / 360 * W) % W, min(H - 1, max(0, int((90 - lat) / 180 * H)))


def main():
    raw = open("assets/coast110.bin", "rb").read()
    v = struct.unpack("<%dh" % (len(raw) // 2), raw)
    rings, cur = [], []
    for lon, lat in zip(v[::2], v[1::2]):
        if lon == -32768:
            rings.append(cur)
            cur = []
        else:
            cur.append((lon / 100, lat / 100))
    rings.append(cur)

    coast = [[False] * W for _ in range(H)]
    for ring in rings:
        for (x0, y0), (x1, y1) in zip(ring, ring[1:]):
            if abs(x1 - x0) > 20 or abs(y1 - y0) > 20:
                continue  # the chain jumps to another landmass
            n = int(max(abs(x1 - x0), abs(y1 - y0)) * 8) + 1
            for k in range(n + 1):
                c, r = cell(x0 + (x1 - x0) * k / n, y0 + (y1 - y0) * k / n)
                coast[r][c] = True

    ocean = [[False] * W for _ in range(H)]
    stack = [cell(*s) for s in SEEDS]
    while stack:
        c, r = stack.pop()
        if r < 0 or r >= H or ocean[r][c] or coast[r][c]:
            continue
        ocean[r][c] = True
        stack += [((c + 1) % W, r), ((c - 1) % W, r), (c, r + 1), (c, r - 1)]

    # A coast cell is land when it touches the interior of a landmass (islands thinner than a cell stay water).
    def interior(r, c):
        return 0 <= r < H and not ocean[r][c % W] and not coast[r][c % W]

    land = [
        [
            not ocean[r][c] and (not coast[r][c] or any(interior(r + dr, c + dc) for dr in (-1, 0, 1) for dc in (-1, 0, 1)))
            for c in range(W)
        ]
        for r in range(H)
    ]
    if "--show" in sys.argv:
        for r in range(0, H, 3):
            print("".join("#" if sum(land[r][c : c + 3]) >= 2 else ("~" if any(coast[r][c : c + 3]) else " ") for c in range(0, W, 3)))
        return
    bits = bytearray(W * H // 8)
    for r in range(H):
        for c in range(W):
            if land[r][c]:
                bits[(r * W + c) // 8] |= 0x80 >> (c % 8)
    open("assets/land.bin", "wb").write(bits)
    print("land fraction %.3f" % (sum(map(sum, land)) / (W * H)))


main()
