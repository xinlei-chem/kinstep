"""Find tick-mark centres. Usage: python3 -I probe_ticks.py img.png xaxis_y left_x right_x"""
import sys
import numpy as np
from PIL import Image

a = np.asarray(Image.open(sys.argv[1]).convert('RGB')).astype(int)
yax, xl, xr = map(int, sys.argv[2:5])
r, g, b = a[..., 0], a[..., 1], a[..., 2]
dark = (r < 120) & (g < 120) & (b < 120)
blue = (b > 150) & (r < 120) & (g < 120)
red = (r > 150) & (g < 140) & (b < 140)


def runs(v):
    """centres (weighted) of contiguous True runs in 1-D bool array"""
    out = []; i = 0
    while i < len(v):
        if v[i]:
            j = i
            while j < len(v) and v[j]:
                j += 1
            out.append((i + j - 1) / 2)
            i = j
        else:
            i += 1
    return out

# x ticks: pixels just below the axis line
band = dark[yax + 2:yax + 6, xl - 5:xr + 5].all(0)
print('x ticks (px):', [x + xl - 5 for x in runs(band)])
# also ticks pointing inward (above axis)
band = dark[yax - 5:yax - 1, xl + 2:xr - 2].all(0)
print('x ticks inward (px):', [x + xl + 2 for x in runs(band)])
lb = blue[:, xl - 6:xl - 2].all(1)
print('left ticks outward (px):', runs(lb))
lb = blue[:, xl + 2:xl + 6].all(1)
print('left ticks inward (px):', runs(lb))
rb = red[:, xr + 2:xr + 6].all(1)
print('right ticks outward (px):', runs(rb))
rb = red[:, xr - 6:xr - 2].all(1)
print('right ticks inward (px):', runs(rb))
