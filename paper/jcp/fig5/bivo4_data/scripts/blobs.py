"""Connected components of exact marker colours. Usage: python3 -I blobs.py img.png x0 x1 y0 y1 [colour ...]"""
import sys
from collections import deque
import numpy as np
from PIL import Image

a = np.asarray(Image.open(sys.argv[1]).convert('RGB')).astype(int)
x0, x1, y0, y1 = map(int, sys.argv[2:6])
COL = {'blue': (0, 0, 255), 'red': (241, 64, 64), 'black': (0, 0, 0)}
for name in (sys.argv[6:] or ['blue', 'red']):
    c = COL[name]
    m = np.all(np.abs(a - np.array(c)) <= 40, axis=2)  # marker colour incl. mild antialias
    m[:y0] = False; m[y1:] = False; m[:, :x0] = False; m[:, x1:] = False
    seen = np.zeros_like(m)
    comps = []
    for y, x in zip(*np.nonzero(m)):
        if seen[y, x]:
            continue
        q = deque([(y, x)]); seen[y, x] = True; pts = []
        while q:
            cy, cx = q.popleft(); pts.append((cy, cx))
            for dy, dx in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                ny, nx = cy + dy, cx + dx
                if m[ny, nx] and not seen[ny, nx]:
                    seen[ny, nx] = True; q.append((ny, nx))
        p = np.array(pts)
        if len(p) < 15:
            continue
        comps.append((len(p), p[:, 1].min(), p[:, 1].max(), p[:, 0].min(), p[:, 0].max(), p[:, 1].mean(), p[:, 0].mean()))
    print(name)
    for c_ in sorted(comps, key=lambda t: t[5]):
        print('  area=%4d x[%d,%d] y[%d,%d] centroid=(%.1f, %.1f)' % c_)
