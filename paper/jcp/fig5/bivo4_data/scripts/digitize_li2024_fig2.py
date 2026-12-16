"""Li et al., JACS 2024, main-text Fig. 2 (left panel): dark SP-SEC optical absorption at 550 nm (blue, left axis)
and current density (red, right axis) versus applied potential, pH 7 KPi.

Source raster: embedded 1000x539 image on main-text page 2 (pdfimages -f 2 -l 3 -png main.pdf), image index 001.
Axes are linear; tick centres were measured with probe_ticks.py (x axis row 447, left axis x 91, right axis x 633).
Markers are filled circles of exact colour blue (0,0,255) / red (255,0,0), single-marker area about 272 px
(diameter 18 px). Each connected component of a marker colour is fitted with k fixed-radius circles,
k = round(area / single area): target-colour pixels score +1, white pixels inside the circle -1.5, pixels already
claimed by an earlier circle 0 (so overlapping markers are separated greedily). The blue dashed line is the
authors' linear fit; it is not digitized, and pixels of it attached to a marker are tolerated by the score.
Usage: python3 -I digitize_li2024_fig2.py img-001.png out.csv
"""
import csv
import sys
import numpy as np
from PIL import Image
from scipy import ndimage

img, out = sys.argv[1], sys.argv[2]
a = np.asarray(Image.open(img).convert('RGB')).astype(int)

X_TICKS = {1.8: 90.5, 2.0: 173.5, 2.2: 257.5, 2.4: 340.5, 2.6: 424.5, 2.8: 507.5, 3.0: 591.5}              # V_RHE
L_TICKS = {0.7: 11.5, 0.6: 69.5, 0.5: 127.5, 0.4: 185.5, 0.3: 244.0, 0.2: 302.5, 0.1: 359.5, 0.0: 417.5}  # mΔOD
R_TICKS = {1.0: 48.0, 0.8: 120.5, 0.6: 192.5, 0.4: 265.5, 0.2: 338.5, 0.0: 410.5}                         # mA cm-2
PLOT = (95, 628, 14, 445)      # x0, x1, y0, y1 inside the axis box
INSET = (100, 320, 0, 180)     # potential-step inset (x0, x1, y0, y1), excluded
R = 9.2
SINGLE = 272.0


def fit(t):
    v = np.array(list(t.keys()), float); p = np.array(list(t.values()), float)
    k, b = np.polyfit(p, v, 1)
    return k, b, float(np.max(np.abs(k * p + b - v)))


cal = {n: fit(t) for n, t in (('U', X_TICKS), ('PIA', L_TICKS), ('J', R_TICKS))}
for n, (k, b, r) in cal.items():
    print('%-3s LSQ max tick residual %.5f, per px %.5f' % (n, r, abs(k)))

white = np.all(a >= 235, axis=2)
yy, xx = np.mgrid[0:a.shape[0], 0:a.shape[1]]


def circles(mask, comp, k):
    """Greedy fit of k circles of radius R to one component; returns [(x, y, score fraction)]."""
    ys, xs = np.nonzero(comp)
    claimed = np.zeros_like(mask)
    res = []
    for _ in range(k):
        best = None
        for cy in np.arange(ys.min() - 2, ys.max() + 2.01, 0.5):
            for cx in np.arange(xs.min() - 2, xs.max() + 2.01, 0.5):
                y0, y1, x0, x1 = int(cy - R - 1), int(cy + R + 2), int(cx - R - 1), int(cx + R + 2)
                inside = (yy[y0:y1, x0:x1] - cy) ** 2 + (xx[y0:y1, x0:x1] - cx) ** 2 <= R * R
                t = mask[y0:y1, x0:x1] & ~claimed[y0:y1, x0:x1] & inside
                w = white[y0:y1, x0:x1] & inside
                s = t.sum() - 1.5 * w.sum()
                if best is None or s > best[0]:
                    best = (s, cx, cy, inside.sum())
        s, cx, cy, area = best
        claimed |= (yy - cy) ** 2 + (xx - cx) ** 2 <= R * R
        res.append((cx, cy, s / area))
    return res


rows = []
for name, col, axis in (('PIA_550nm', (0, 0, 255), 'PIA'), ('current', (255, 0, 0), 'J')):
    m = np.all(np.abs(a - np.array(col)) <= 60, axis=2)
    x0, x1, y0, y1 = PLOT
    m[:, :x0] = False; m[:, x1:] = False; m[:y0] = False; m[y1:] = False
    ix0, ix1, iy0, iy1 = INSET
    m[iy0:iy1, ix0:ix1] = False
    lab, n = ndimage.label(m)
    for i in range(1, n + 1):
        comp = lab == i
        area = comp.sum()
        if area < 0.5 * SINGLE:        # dash segments of the fit line
            continue
        k = max(1, int(round(area / SINGLE)))
        if name == 'current':
            # PIA and current are recorded at the same potential steps, so each current blob holds at least
            # as many markers as there are PIA marker columns over its x range (three red markers at
            # 2.21-2.26 V overlap so tightly that their area only counts as two).
            xs = np.nonzero(comp)[1]
            k = max(k, len({round(r[5]) for r in rows if r[0] == 'PIA_550nm' and xs.min() - 2 <= r[5] <= xs.max() + 2}))
        for cx, cy, frac in circles(m, comp, k):
            if k > 1:
                upx, note = 1.5, 'overlapping markers (%d in one blob); circle fit' % k
            elif area > 1.15 * SINGLE:
                upx, note = 1.0, 'dashed fit line touches marker; circle fit'
            else:
                upx, note = 0.5, ''
            if frac < 0.6:
                upx, note = 2.0, 'UNCERTAIN: marker mostly hidden; circle fit (fill %.2f)' % frac
            ku, bu, _ = cal['U']; kv, bv, rv = cal[axis]
            U, V = ku * cx + bu, kv * cy + bv
            rows.append((name, U, V, abs(ku) * upx + cal['U'][2], abs(kv) * upx + rv, cx, cy, note))

rows.sort(key=lambda r: (r[0] != 'PIA_550nm', r[1]))
with open(out, 'w', newline='', encoding='utf-8') as fh:
    w = csv.writer(fh)
    w.writerow(['series', 'point', 'U', 'u_U', 'PIA_550nm', 'J', 'u_y', 'x_px', 'y_px', 'note'])
    w.writerow(['-', '-', 'V_RHE', 'V', 'mDOD', 'mA cm-2', 'same unit as y', 'px', 'px', '-'])
    cnt = {}
    for name, U, V, uU, uV, cx, cy, note in rows:
        cnt[name] = cnt.get(name, 0) + 1
        w.writerow([name, cnt[name], '%.4f' % U, '%.4f' % uU,
                    '%.4f' % V if name == 'PIA_550nm' else '', '%.4f' % V if name == 'current' else '',
                    '%.4f' % uV, '%.1f' % cx, '%.1f' % cy, note])
print(cnt, '->', out)
