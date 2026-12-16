"""List filled/stroked paths of a pdftocairo SVG page with their bounding boxes in page points.
Usage: python3 -I svg_paths.py page.svg x0 x1 y0 y1   (only paths whose bbox centre lies inside the window)
Handles the absolute M/L/C/Z commands and matrix(...) transforms that pdftocairo emits.
"""
import re
import sys
import xml.etree.ElementTree as ET

x0, x1, y0, y1 = map(float, sys.argv[2:6])
NS = '{http://www.w3.org/2000/svg}'


def parse_tf(s):
    m = [1, 0, 0, 1, 0, 0]
    if s:
        mm = re.match(r'matrix\(([^)]*)\)', s)
        if mm:
            m = [float(v) for v in re.split(r'[ ,]+', mm.group(1).strip())]
    return m


def mul(a, b):
    """compose affine a∘b (apply b first)"""
    return [a[0] * b[0] + a[2] * b[1], a[1] * b[0] + a[3] * b[1], a[0] * b[2] + a[2] * b[3], a[1] * b[2] + a[3] * b[3],
            a[0] * b[4] + a[2] * b[5] + a[4], a[1] * b[4] + a[3] * b[5] + a[5]]


def walk(el, tf):
    tf = mul(tf, parse_tf(el.get('transform')))
    if el.tag == NS + 'path':
        nums = [float(v) for v in re.findall(r'-?\d*\.?\d+(?:e-?\d+)?', el.get('d', ''))]
        pts = [(tf[0] * nums[i] + tf[2] * nums[i + 1] + tf[4], tf[1] * nums[i] + tf[3] * nums[i + 1] + tf[5]) for i in range(0, len(nums) - 1, 2)]
        if pts:
            xs = [p[0] for p in pts]; ys = [p[1] for p in pts]
            cx, cy = (min(xs) + max(xs)) / 2, (min(ys) + max(ys)) / 2
            if x0 <= cx <= x1 and y0 <= cy <= y1:
                st = el.get('style', '') + ' fill=' + str(el.get('fill')) + ' stroke=' + str(el.get('stroke'))
                print('c=(%.3f, %.3f) w=%.3f h=%.3f n=%d %s %s' % (cx, cy, max(xs) - min(xs), max(ys) - min(ys), len(pts), re.sub(r'\s+', ' ', st)[:90], el.get('d', '')[:40]))
    for ch in el:
        walk(ch, tf)


walk(ET.parse(sys.argv[1]).getroot(), [1, 0, 0, 1, 0, 0])
