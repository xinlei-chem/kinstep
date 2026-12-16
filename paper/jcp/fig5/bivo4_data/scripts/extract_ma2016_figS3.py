"""Ma et al., ACS Energy Lett. 2016, SI Fig. S3: steady-state PIA (550 nm) and photocurrent vs light intensity, 1.7 V_RHE.

The figure is vector graphics (SI page 5), so marker centres are read exactly from the drawing paths:
  pdftocairo -f 5 -l 5 -svg si.pdf page5.svg
Black filled circles = PIA (left axis), red filled squares = photocurrent (right axis); centre = bbox centre of each
marker path (page points). Axis calibration uses the major tick paths, matched to the tick labels from pdftotext -bbox.
Usage: python3 -I extract_ma2016_figS3.py page5.svg out.csv
"""
import csv
import re
import sys
import xml.etree.ElementTree as ET
import numpy as np

NS = '{http://www.w3.org/2000/svg}'
X_TICKS = {0: 228.270, 10: 245.414, 20: 262.594, 30: 279.738, 40: 296.883, 50: 314.027, 60: 331.172, 70: 348.356, 80: 365.500, 90: 382.645}
L_TICKS = {0.00: 234.898, 0.05: 218.973, 0.10: 203.043, 0.15: 187.078, 0.20: 171.148, 0.25: 155.223, 0.30: 139.258, 0.35: 123.328, 0.40: 107.402}
R_TICKS = {0.0: 234.898, 0.2: 212.816, 0.4: 190.695, 0.6: 168.609, 0.8: 146.488, 1.0: 124.402}
WIN = (222, 390, 108, 236)   # plot box interior, page points


def tf_of(s):
    m = re.match(r'matrix\(([^)]*)\)', s or '')
    return [float(v) for v in re.split(r'[ ,]+', m.group(1).strip())] if m else [1, 0, 0, 1, 0, 0]


def mul(a, b):
    return [a[0] * b[0] + a[2] * b[1], a[1] * b[0] + a[3] * b[1], a[0] * b[2] + a[2] * b[3], a[1] * b[2] + a[3] * b[3],
            a[0] * b[4] + a[2] * b[5] + a[4], a[1] * b[4] + a[3] * b[5] + a[5]]


markers = {'circle': [], 'square': []}


def walk(el, tf):
    tf = mul(tf, tf_of(el.get('transform')))
    if el.tag == NS + 'path' and el.get('fill') in ('rgb(0%, 0%, 0%)', 'rgb(100%, 0%, 0%)'):
        d = el.get('d', '')
        nums = [float(v) for v in re.findall(r'-?\d*\.?\d+(?:e-?\d+)?', d)]
        pts = [(tf[0] * nums[i] + tf[2] * nums[i + 1] + tf[4], tf[1] * nums[i] + tf[3] * nums[i + 1] + tf[5]) for i in range(0, len(nums) - 1, 2)]
        xs = [p[0] for p in pts]; ys = [p[1] for p in pts]
        cx, cy, w = (min(xs) + max(xs)) / 2, (min(ys) + max(ys)) / 2, max(xs) - min(xs)
        if WIN[0] <= cx <= WIN[1] and WIN[2] <= cy <= WIN[3] and 3 < w < 6:
            kind = 'circle' if ('C' in d and el.get('fill') == 'rgb(0%, 0%, 0%)') else ('square' if el.get('fill') == 'rgb(100%, 0%, 0%)' else None)
            if kind:
                markers[kind].append((cx, cy))
    for ch in el:
        walk(ch, tf)


def fit(t):
    v = np.array(list(t.keys()), float); p = np.array(list(t.values()), float)
    k, b = np.polyfit(p, v, 1)
    return k, b, float(np.max(np.abs(k * p + b - v)))


walk(ET.parse(sys.argv[1]).getroot(), [1, 0, 0, 1, 0, 0])
kx, bx, rx = fit(X_TICKS); kl, bl, rl = fit(L_TICKS); kr, br, rr = fit(R_TICKS)
print('tick LSQ max residual: I %.4f %%, PIA %.5f mOD, J %.5f mA cm-2' % (rx, rl, rr))
print('markers found: circles %d, squares %d' % (len(markers['circle']), len(markers['square'])))

circ = sorted(markers['circle']); sq = sorted(markers['square'])
rows = []
for i, (cx, cy) in enumerate(circ, 1):
    # the photocurrent square drawn at the same x (same measurement)
    m = [s for s in sq if abs(s[0] - cx) < 0.01]
    j = kr * m[0][1] + br if len(m) == 1 else ''
    note = '' if len(m) == 1 else 'no unique photocurrent marker at this x'
    rows.append([i, round(kx * cx + bx, 3), round(kl * cy + bl, 4), '' if j == '' else round(j, 4), round(cx, 3), round(cy, 3), '' if not m else round(m[0][1], 3), note])
unpaired = [s for s in sq if not any(abs(s[0] - c[0]) < 0.01 for c in circ)]
print('unpaired squares:', unpaired)

with open(sys.argv[2], 'w', newline='', encoding='utf-8') as f:
    w = csv.writer(f)
    w.writerow(['point', 'intensity', 'PIA_550nm', 'J_photo', 'x_pt', 'y_pt_PIA', 'y_pt_J', 'note'])
    w.writerow(['-', '% of AM 1.5', 'mOD', 'mA cm-2', 'pt', 'pt', 'pt', '-'])
    w.writerows(rows)
for r in rows:
    print(r[:4], r[7])
