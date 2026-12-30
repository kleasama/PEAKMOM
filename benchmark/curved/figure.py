"""Handbook figures: orthographic drawing of the curved triangles as SVG or TikZ.  No plot library.

python3 curved/figure.py [sphere <level> | pifa <size>] [out.svg|out.tex] [flat]
"""
import argparse
import os
import pathlib
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, os.pardir, 'mom_core'))
from geometry import CORNERS, sphere_mesh

OUT = os.path.join(os.path.dirname(HERE), 'reports', 'mesh.svg')
EDGE = np.linspace(0, 1, 9)[:, None]


def project(x, az=-55.0, el=28.0):
    """Screen coordinates (..., 2) and depth (...) of points x for the view angles in degrees."""
    a, e = np.radians(az), np.radians(el)
    right = np.array([-np.sin(a), np.cos(a), 0.0])
    look = np.array([np.cos(e)*np.cos(a), np.cos(e)*np.sin(a), np.sin(e)])          # toward the eye
    up = np.cross(look, right)
    return np.stack([x @ right, x @ up], -1), x @ look


def outlines(mesh, az=-55.0, el=28.0, cull=False, edge=EDGE):
    """Outline polygons (n, m, 2) on the screen, far triangles first, their mid-edge nodes (n, 3, 2) and
    their triangle numbers.  cull: drop triangles that face away (closed surface)."""
    u = np.concatenate([CORNERS[i] + edge[:-1]*(CORNERS[(i + 1) % 3] - CORNERS[i]) for i in range(3)])
    t = np.arange(mesh.nt)
    xy, depth = project(mesh.y(t, u), az, el)
    order = np.argsort(depth.mean(1))
    if cull:
        facing = project(mesh.normal(t, np.full((mesh.nt, 2), 1/3)), az, el)[1] > 0
        order = order[facing[order]]
    mid = project(mesh.y(t, np.array([[.5, .5], [0, .5], [.5, 0]])), az, el)[0]
    return xy[order], mid[order], order


def svg(mesh, path, az=-55.0, el=28.0, width=640, cull=False, mark=None):
    """Write the mesh drawing as SVG: filled curved triangles, dots at the mid-edge nodes.
    mark (nt,) bool: triangles in the second colour."""
    xy, mid, order = outlines(mesh, az, el, cull)
    mark = np.zeros(mesh.nt, bool) if mark is None else mark
    lo, hi = xy.reshape(-1, 2).min(0), xy.reshape(-1, 2).max(0)
    s = (width - 20)/(hi[0] - lo[0])
    px = lambda q: (10 + s*(q[..., 0] - lo[0]), 10 + s*(hi[1] - q[..., 1]))
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {s*(hi[1] - lo[1]) + 20:.0f}">']
    for poly, m, t in zip(xy, mid, order):
        x, y = px(poly)
        pts = ' '.join(f'{a:.1f},{b:.1f}' for a, b in zip(x, y))
        out.append(f'<polygon points="{pts}" fill="{"#f6dcc6" if mark[t] else "#dfe8f5"}" stroke="#1f3f7a" '
                   'stroke-width="1" stroke-linejoin="round"/>')
        x, y = px(m)
        out += [f'<circle cx="{a:.1f}" cy="{b:.1f}" r="1.3" fill="#1f3f7a"/>' for a, b in zip(x, y)]
    pathlib.Path(path).write_text('\n'.join(out + ['</svg>']) + '\n')


def tikz(mesh, path, az=-55.0, el=28.0, width=11.0, cull=False, mark=None):
    """Write the mesh drawing as a TikZ picture (width in cm)."""
    xy, _, order = outlines(mesh, az, el, cull, EDGE[::2])
    mark = np.zeros(mesh.nt, bool) if mark is None else mark
    lo, hi = xy.reshape(-1, 2).min(0), xy.reshape(-1, 2).max(0)
    s = width/(hi[0] - lo[0])
    out = ['\\begin{tikzpicture}[line join=round]']
    for poly, t in zip(xy, order):
        pts = ' -- '.join(f'({s*(a - lo[0]):.2f},{s*(b - lo[1]):.2f})' for a, b in poly)
        out.append(f'\\filldraw[fill={"orange!25" if mark[t] else "blue!8"}, draw=blue!50!black, '
                   f'line width=0.3pt] {pts} -- cycle;')
    pathlib.Path(path).write_text('\n'.join(out + ['\\end{tikzpicture}']) + '\n')


def plot(path, x, curves, xlabel, ylabel, size=(120, 62), every=1):
    """Write line curves as a pgfplots axis (docs/fig: cv_rcs, cv_rcs_err, cv_coated).
    curves: (label, y, pgfplots style); size in mm."""
    out = ['\\begin{tikzpicture}',
           f'\\begin{{axis}}[width={size[0]}mm,height={size[1]}mm,xmin={x[0]:g},xmax={x[-1]:g},xlabel={{{xlabel}}},'
           f'ylabel={{{ylabel}}},grid=major,grid style={{gray!25}},tick label style={{font=\\scriptsize}},'
           'label style={font=\\scriptsize},legend style={font=\\tiny,draw=none,'
           f'at={{(0.5,{-10.8/(size[1] - 17):.2f})}},anchor=north,'
           'legend columns=3},thick]']
    for label, y, style in curves:
        pts = ''.join(f'({a:g},{b:.3f})' for a, b in zip(x[::every], y[::every]))
        out += [f'\\addplot[{style}] coordinates {{{pts}}};', f'\\addlegendentry{{{label}}}']
    pathlib.Path(path).write_text('\n'.join(out + ['\\end{axis}', '\\end{tikzpicture}']) + '\n')


def main(argv):
    """Write one drawing; returns its number of triangles."""
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0],
                                 usage='figure.py [sphere <level> | pifa <size>] [out.svg|out.tex] [flat]')
    ap.add_argument('kind', nargs='?', choices=('sphere', 'pifa'), default='sphere')
    ap.add_argument('size', nargs='?', default='1', help='icosphere level or PIFA mesh size (default 1)')
    ap.add_argument('path', nargs='?', default=OUT, help='.svg or .tex file (default reports/mesh.svg)')
    a, curved = ap.parse_args([w for w in argv if w != 'flat']), 'flat' not in argv
    if a.kind == 'sphere':
        mesh, mark = sphere_mesh(int(a.size), curved), None
    else:
        import pifa
        mesh, _, tri = pifa.build(float(a.size), curved)
        mark = tri[:, :, 2].max(1) > 0                          # plate, short wall, feed strip
    os.makedirs(os.path.dirname(os.path.abspath(a.path)), exist_ok=True)
    (tikz if a.path.endswith('.tex') else svg)(mesh, a.path, cull=a.kind == 'sphere', mark=mark)
    print(a.path)
    return mesh.nt


if __name__ == '__main__':
    print(main(sys.argv[1:]), 'triangles')
