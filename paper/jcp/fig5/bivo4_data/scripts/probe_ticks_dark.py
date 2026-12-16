"""Find tick-mark centres on black axes (all four sides, inward and outward).
Usage: python3 -I probe_ticks_dark.py img.png left_x right_x top_y bottom_y
Prints run centres of dark pixels in 4-px bands just inside/outside each axis line.
"""
import sys
import numpy as np
from PIL import Image

a = np.asarray(Image.open(sys.argv[1]).convert('RGB')).astype(int)
xl, xr, yt, yb = map(int, sys.argv[2:6])
dark = a.sum(2) < 300


def runs(v, off):
    out = []; i = 0
    while i < len(v):
        if v[i]:
            j = i
            while j < len(v) and v[j]:
                j += 1
            out.append((i + j - 1) / 2 + off)
            i = j
        else:
            i += 1
    return out


for gap in (2, 3):
    print('gap', gap)
    print(' bottom outward', runs(dark[yb + gap:yb + gap + 4, xl + 3:xr - 2].all(0), xl + 3))
    print(' bottom inward ', runs(dark[yb - gap - 3:yb - gap + 1, xl + 3:xr - 2].all(0), xl + 3))
    print(' left outward  ', runs(dark[yt + 3:yb - 2, xl - gap - 3:xl - gap + 1].all(1), yt + 3))
    print(' left inward   ', runs(dark[yt + 3:yb - 2, xl + gap:xl + gap + 4].all(1), yt + 3))
