"""Li et al., JACS 2024, main-text Fig. 4a: operando photovoltage V_photo vs LED intensity phi (1.7 V_RHE, pH 7).

Source raster: embedded 690x1230 image on main-text page 3 (pdfimages -f 2 -l 3 -png main.pdf), image index 004,
panel (a) = top half. x axis is log10, y axis linear. Marker centres: circles.py, R = 8.4 px, THR = 0.6, black.
The black dashed line is the authors' logarithmic fit and is not digitized.
Usage: python3 -I digitize_li2024_fig4a.py out.csv
"""
import csv
import sys
import numpy as np

X_TICKS = {-1: 234.5, 0: 379.5, 1: 524.0}        # log10(phi / mW cm-2)
Y_TICKS = {0.5: 355.0, 1.0: 218.75, 1.5: 82.0}    # V

# (x_px, y_px, centre uncertainty px, note)
PTS = [
    (192.0, 441.0, 0.5, ''),
    (235.0, 440.5, 1.0, 'dashed fit line touches marker'),
    (261.0, 422.5, 0.5, ''),
    (260.5, 402.0, 1.0, 'dashed fit line crosses marker'),
    (337.0, 336.5, 1.0, 'dashed fit line crosses marker'),
    (362.5, 326.0, 0.5, ''),
    (402.0, 272.5, 1.0, 'overlaps next point; circle fit'),
    (406.0, 254.5, 1.0, 'overlaps previous point; circle fit'),
    (482.0, 196.5, 1.0, 'dashed fit line crosses marker'),
    (525.5, 121.0, 1.0, 'cluster of 4 overlapping markers; circle fit'),
    (539.0, 137.5, 1.0, 'cluster of 4 overlapping markers; circle fit'),
    (539.5, 115.5, 1.5, 'cluster of 4 overlapping markers; circle fit'),
    (550.5, 127.0, 1.0, 'cluster of 4 overlapping markers; circle fit'),
    (569.0, 125.5, 0.5, ''),
    (576.5, 91.0, 1.0, 'overlaps next point; circle fit'),
    (583.0, 78.5, 1.5, 'overlaps previous point; circle fit'),
]


def fit(t):
    v = np.array(list(t.keys()), float); p = np.array(list(t.values()), float)
    k, b = np.polyfit(p, v, 1)
    return k, b, float(np.max(np.abs(k * p + b - v)))


kx, bx, rx = fit(X_TICKS)
ky, by, ry = fit(Y_TICKS)
print('LSQ max tick residual: log10(phi) %.4f, V %.4f; per px: log10(phi) %.5f, V %.5f' % (rx, ry, abs(kx), abs(ky)))
# readback: calibrate on outer ticks, read the middle one, plus the x-axis line (V = 0 at y = 492)
k2 = (1.5 - 0.5) / (82.0 - 355.0)
print('readback: phi tick 1 ->', round(10 ** (-1 + 2 / (524.0 - 234.5) * (379.5 - 234.5)), 4),
      '; V tick 1.0 ->', round(0.5 + k2 * (218.75 - 355.0), 4), '; x-axis line V 0 ->', round(0.5 + k2 * (492 - 355.0), 4))

rows = []
for i, (xp, yp, u, note) in enumerate(PTS, 1):
    lg = kx * xp + bx; v = ky * yp + by
    u_lg = abs(kx) * u + rx
    phi = 10 ** lg
    rows.append([i, round(phi, 4), round(phi * (10 ** u_lg - 1), 4), round(v, 4), round(abs(ky) * u + ry, 4), xp, yp, note])

with open(sys.argv[1], 'w', newline='', encoding='utf-8') as f:
    w = csv.writer(f)
    w.writerow(['point', 'phi', 'u_phi', 'V_photo', 'u_V_photo', 'x_px', 'y_px', 'note'])
    w.writerow(['-', 'mW cm-2', 'mW cm-2', 'V', 'V', 'px', 'px', '-'])
    w.writerows(rows)
for r in rows:
    print(r[:5])
