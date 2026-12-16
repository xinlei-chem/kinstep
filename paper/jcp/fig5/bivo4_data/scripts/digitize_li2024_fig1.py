"""Li et al., JACS 2024, main-text Fig. 1: dark J-U trace and chopped-light J-U (one-sun-equivalent LED).

Source raster: embedded 693x560 image on main-text page 2 (pdfimages -f 2 -l 3 -png main.pdf), image index 000.
Dark curve (blue): per pixel column, centre of the blue line (blue is drawn on top of the red baseline).
Light curve (red, chopped): a light-on period is a maximal run of columns with red pixels above the blue baseline
(legend area excluded). Its value is taken at the run's last column, i.e. the top corner of the falling edge:
top red pixel + half the line width. This is the current at the end of the on period, after the turn-on spike.
Usage: python3 -I digitize_li2024_fig1.py img.png out.csv   (one csv, both series)
"""
import csv
import sys
import numpy as np
from PIL import Image

img, out = sys.argv[1], sys.argv[2]
a = np.asarray(Image.open(img).convert('RGB')).astype(int)
red = (a[..., 0] > 200) & (a[..., 1] < 120) & (a[..., 2] < 120)
blue = (a[..., 2] > 200) & (a[..., 0] < 120) & (a[..., 1] < 120)

X_TICKS = {1.0: 224.0, 1.5: 370.0, 2.0: 516.0, 2.5: 662.0}                          # V_RHE
Y_TICKS = {0.0: 461.0, 0.5: 376.0, 1.0: 290.5, 1.5: 205.5, 2.0: 120.0, 2.5: 34.5}  # mA cm-2
XL, XR, YT, YB = 109, 690, 2, 468   # inside of the axis box


def fit(t):
    v = np.array(list(t.keys())); p = np.array(list(t.values()))
    k, b = np.polyfit(p, v, 1)
    return k, b, float(np.max(np.abs(k * p + b - v)))


kx, bx, rx = fit(X_TICKS)
ky, by, ry = fit(Y_TICKS)
print('LSQ max tick residual: U %.4f V, J %.4f mA cm-2; per px: U %.5f, J %.5f' % (rx, ry, abs(kx), abs(ky)))
for name, t in [('U', X_TICKS), ('J', Y_TICKS)]:
    it = sorted(t.items()); (v0, p0), (v1, p1) = it[0], it[-1]
    print(name, 'end-tick readback (true, read):', [(v, round(v0 + (v1 - v0) / (p1 - p0) * (p - p0), 4)) for v, p in it[1:-1]])

rows = []
# dark trace
for x in range(XL, XR):
    ys = np.nonzero(blue[YT:YB, x])[0] + YT
    if len(ys) == 0 or (ys.max() - ys.min()) > 9:
        continue
    if red[max(ys.min() - 1, 0):ys.max() + 2, x].any():
        continue  # partially covered by red
    yc = (ys.min() + ys.max()) / 2
    rows.append(['dark', round(kx * x + bx, 4), round(ky * yc + by, 4), round(abs(kx) * 1 + rx, 4), round(abs(ky) * 1 + ry, 4), x, yc, ''])

# light chopped trace
BASE_TOP = 458         # rows >= this are covered by the blue dark line drawn on top
above = red.copy(); above[BASE_TOP:] = False
above[:60, :260] = False   # legend box (red legend line at y~27); data there never exceed J ~0.5
cnt = above.sum(0)
top = np.where(cnt > 0, np.argmax(above, axis=0), 10**6)
# plateau column: only the (sloped) horizontal line, <= 8 px of red and either under half the tallest column within
# +-4 px or, high above the baseline, with no edge nearby at all (last plateau at the end of the scan);
# edge column: part of a rise/fall line (small chops near the baseline have edges of only 7-9 px)
W = a.shape[1]
kind = []
for x in range(W):
    nb = cnt[max(x - 4, 0):min(x + 5, W)].max()
    lone_high = nb <= 8 and top[x] < BASE_TOP - 30
    kind.append('-' if cnt[x] == 0 else ('h' if cnt[x] <= 8 and (cnt[x] < 0.5 * nb or lone_high) else 'v'))
n_on = 0
x = XL
while x < XR:
    if kind[x] != 'h':
        x += 1
        continue
    s = x
    while x < XR and kind[x] == 'h':
        x += 1
    e = x - 1
    ys = np.nonzero(above[:, e])[0]
    yc = (ys.min() + ys.max()) / 2
    lt, rt = top[s - 1], top[e + 1]
    # a real light-on plateau sits at the top of both neighbouring edges; the bottom of a fall/rise "V" does not
    if kind[s - 1] != 'v' or (yc - min(lt, rt)) > 8:
        continue
    # chops below ~0.78 V (J < ~0.03 mA cm-2) sit under the dark line and cannot be read: left out, not filled
    if yc > BASE_TOP - 3:
        continue
    note = 'end of scan, no falling edge' if kind[e + 1] != 'v' else ''
    n_on += 1
    rows.append(['light_on_end', round(kx * e + bx, 4), round(ky * yc + by, 4), round(abs(kx) * 1.5 + rx, 4), round(abs(ky) * 1.5 + ry, 4), e, yc, note])
print('dark columns:', sum(r[0] == 'dark' for r in rows), 'light-on segments:', n_on)

with open(out, 'w', newline='', encoding='utf-8') as f:
    w = csv.writer(f)
    w.writerow(['series', 'U', 'J', 'u_U', 'u_J', 'x_px', 'y_px', 'note'])
    w.writerow(['-', 'V_RHE', 'mA cm-2', 'V', 'mA cm-2', 'px', 'px', '-'])
    w.writerows(rows)
for r in rows:
    if r[0] == 'light_on_end':
        print(r[:3], r[7])
