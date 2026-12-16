"""Greedy fixed-radius circle fitting for overlapping scatter markers.
Usage: python3 -I circles.py img.png colour(blue|red|black) x0 x1 y0 y1 [ymax_valid]
Env: R (marker radius px, default 6.75), THR (stop when best score < THR * marker area, default 0.35),
     XMIN (ignore columns <= XMIN, e.g. a same-coloured y axis; default 132).
Pixels of the target colour score +1, white pixels inside the circle score -1.5,
anything else (other series drawn on top, dashed line, axis, clipped region) is neutral.
"""
import os
import sys
import numpy as np
from PIL import Image

a = np.asarray(Image.open(sys.argv[1]).convert('RGB')).astype(int)
name = sys.argv[2]
x0, x1, y0, y1 = map(int, sys.argv[3:7])
ymax_valid = int(sys.argv[7]) if len(sys.argv) > 7 else 10**9
COL = {'blue': (0, 0, 255), 'red': (241, 64, 64), 'black': (0, 0, 0)}
tgt = np.all(np.abs(a - np.array(COL[name])) <= 40, axis=2)
white = np.all(a >= 235, axis=2)
H, W = tgt.shape
yy, xx = np.mgrid[0:H, 0:W]
valid = (yy < ymax_valid) & (xx > int(os.environ.get('XMIN', '132')))
tgt &= valid
white &= valid
R = float(os.environ.get('R', '6.75'))
THR = float(os.environ.get('THR', '0.35'))
unexpl = tgt.copy()
unexpl[:y0] = False; unexpl[y1:] = False; unexpl[:, :x0] = False; unexpl[:, x1:] = False
full_area = np.pi * R * R
found = []
while True:
    best = None
    for cy in np.arange(y0 - 3, y1 + 3, 0.5):
        for cx in np.arange(x0 - 3, x1 + 3, 0.5):
            ys, xs = slice(int(cy - R - 1), int(cy + R + 2)), slice(int(cx - R - 1), int(cx + R + 2))
            d2 = (yy[ys, xs] - cy) ** 2 + (xx[ys, xs] - cx) ** 2
            inside = d2 <= R * R
            s = (unexpl[ys, xs] & inside).sum() - 1.5 * (white[ys, xs] & inside).sum()
            if best is None or s > best[0]:
                best = (s, cx, cy, int((unexpl[ys, xs] & inside).sum()), int((white[ys, xs] & inside).sum()))
    if best[0] < THR * full_area:
        break
    s, cx, cy, n_own, n_white = best
    found.append(best)
    d2 = (yy - cy) ** 2 + (xx - cx) ** 2
    unexpl &= ~(d2 <= (R + 0.8) ** 2)
for s, cx, cy, n_own, n_white in sorted(found, key=lambda t: t[1]):
    print('centre=(%.1f, %.1f) own_px=%d white_px=%d score=%.1f' % (cx, cy, n_own, n_white, s))
print('unexplained target px left:', int(unexpl.sum()))
