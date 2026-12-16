"""Li et al., JACS 2024, SI Fig. S4: pixel -> data for PIA(550 nm) and photocurrent vs LED intensity at 1.7 V_RHE.

Source raster: the embedded 733x560 PNG on SI page 7 (pdfimages -f 7 -l 7 -png si.pdf), image index 001.
Marker centres come from blobs.py (isolated markers: bounding-box centre of the exact marker colour)
and circles.py (overlapping markers: greedy fixed-radius circle fit, R = 6.75 px).
Usage: python3 -I digitize_li2024_figS4.py <out.csv>
"""
import csv
import sys
import numpy as np

# Tick-mark centres (px) measured with probe_ticks.py; all three axes are linear.
X_TICKS = {0: 139.5, 5: 229.0, 10: 318.5, 15: 408.0, 20: 497.0, 25: 586.0}
L_TICKS = {0.0: 467.0, 0.2: 366.0, 0.4: 266.0, 0.6: 165.0, 0.8: 64.5}             # PIA, mΔOD
R_TICKS = {0.0: 467.0, 0.5: 400.0, 1.0: 332.5, 1.5: 266.0, 2.0: 198.5, 2.5: 131.5, 3.0: 64.5}  # J, mA cm-2

# (x_px, y_px, centre uncertainty px, note)
BLUE = [
    (140.5, 456.5, 1.5, 'near origin; lower part hidden under red markers; circle fit'),
    (142.5, 439.0, 0.5, ''),
    (142.5, 419.0, 0.5, ''),
    (149.0, 357.0, 1.0, 'overlaps next point; circle fit'),
    (153.5, 347.5, 1.0, 'overlaps previous point; circle fit'),
    (165.5, 297.0, 0.5, ''),
    (167.5, 279.0, 0.5, ''),
    (231.5, 225.0, 0.5, ''),
    (323.0, 153.0, 0.5, ''),
    (369.0, 169.5, 0.5, 'one of two repeats at the same intensity'),
    (369.0, 148.0, 0.5, 'one of two repeats at the same intensity'),
    (414.5, 159.0, 0.5, ''),
    (506.0, 157.5, 0.5, ''),
    (552.0, 124.5, 0.5, ''),
    (598.0, 112.5, 0.5, ''),
]
RED = [
    (141.5, 464.0, 2.0, 'UNCERTAIN: cluster at origin, half clipped by x axis, under dashed fit line; circle fit'),
    (152.5, 458.5, 2.0, 'UNCERTAIN: cluster at origin, under dashed fit line; circle fit'),
    (165.5, 449.5, 1.5, 'overlaps next point; circle fit'),
    (167.0, 445.5, 2.5, 'UNCERTAIN: mostly hidden behind previous point; circle fit on 37 visible px'),
    (231.5, 390.5, 0.5, 'dashed line crosses marker'),
    (323.0, 300.0, 0.5, ''),
    (369.0, 262.5, 0.5, 'one of two repeats at the same intensity'),
    (369.0, 277.0, 0.5, 'one of two repeats at the same intensity'),
    (414.5, 258.5, 0.5, ''),
    (506.5, 190.5, 0.5, 'dashed line crosses marker'),
    (552.0, 163.5, 0.5, 'dashed line crosses marker'),
    (597.5, 126.5, 0.5, ''),
]


def fit(ticks):
    """Least-squares value = a*px + b over all ticks; returns a, b, max |residual| in data units."""
    v = np.array(list(ticks.keys()), float); p = np.array(list(ticks.values()), float)
    a, b = np.polyfit(p, v, 1)
    return a, b, float(np.max(np.abs(a * p + b - v)))


def readback(ticks):
    """Calibrate on the two end ticks only, read back the interior ticks; returns list of (true, read)."""
    items = sorted(ticks.items()); (v0, p0), (v1, p1) = items[0], items[-1]
    a = (v1 - v0) / (p1 - p0)
    return [(v, v0 + a * (p - p0)) for v, p in items[1:-1]]


ax, bx, rx = fit(X_TICKS)
al, bl, rl = fit(L_TICKS)
ar, br, rr = fit(R_TICKS)
for name, t in [('x', X_TICKS), ('PIA', L_TICKS), ('J', R_TICKS)]:
    print(name, 'end-tick calibration, interior readback (true, read):', [(v, round(r, 4)) for v, r in readback(t)])
print('LSQ max tick residual: x %.3f mW cm-2, PIA %.4f mDOD, J %.4f mA cm-2' % (rx, rl, rr))
print('scale per px: x %.4f, PIA %.5f, J %.5f' % (abs(ax), abs(al), abs(ar)))

rows = []
for series, pts, a_y, b_y, res_y in [('PIA_550nm', BLUE, al, bl, rl), ('photocurrent', RED, ar, br, rr)]:
    for i, (xp, yp, u, note) in enumerate(pts, 1):
        phi = ax * xp + bx; y = a_y * yp + b_y
        u_phi = abs(ax) * u + rx; u_y = abs(a_y) * u + res_y
        pia, j = (y, '') if series == 'PIA_550nm' else ('', y)
        rows.append([series, i, round(phi, 3), round(u_phi, 3), '' if pia == '' else round(pia, 4), '' if j == '' else round(j, 4),
                     round(u_y, 4), xp, yp, note])

with open(sys.argv[1], 'w', newline='', encoding='utf-8') as f:
    w = csv.writer(f)
    w.writerow(['series', 'point', 'phi', 'u_phi', 'PIA_550nm', 'J_photo', 'u_y', 'x_px', 'y_px', 'note'])
    w.writerow(['-', '-', 'mW cm-2', 'mW cm-2', 'mDOD', 'mA cm-2', 'same unit as y', 'px', 'px', '-'])
    w.writerows(rows)
for r in rows:
    print(r[:7], r[9][:30])
