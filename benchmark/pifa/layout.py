"""Layout of the conformal PIFA on a cylinder: ground patch, short wall, plate, feed strip, as triangles.

Lengths in wavelengths.  Sheet coordinates (a, b, h): a along the arc, b along the axis, h above the ground;
x = (RC + h) sin(a / RC), y = b, z = (RC + h) cos(a / RC) - RC.
"""
import numpy as np

RC = 0.4                                     # radius of the platform
GROUND = (0.50, 0.36)                        # arc length, width
PLATE = (0.23, 0.16)                         # arc length, width
HEIGHT = 0.02                                # plate above ground
WALL = 0.10                                  # arc position of the short wall, from the ground edge
FEED = (0.04, 0.04)                          # feed strip: arc distance from the wall, width


def to_space(q):
    """Sheet coordinates (..., 3) to points."""
    r, ang = RC + q[..., 2], q[..., 0]/RC
    return np.stack([r*np.sin(ang), q[..., 1], r*np.cos(ang) - RC], -1)


def lines(marks, size):
    """Grid lines through the marks with spacing at most size."""
    marks = sorted(set(np.round(marks, 12)))
    out = [marks[0]]
    for lo, hi in zip(marks, marks[1:]):
        n = max(1, int(np.ceil((hi - lo)/size - 1e-9)))
        out += list(lo + (hi - lo)*np.arange(1, n + 1)/n)
    return np.array(out)


def sheets(size):
    """Triangles in sheet coordinates (nt, 3, 3) and the feed edge (2, 3) at the ground."""
    a0 = -GROUND[0]/2 + WALL
    b0 = -PLATE[1]/2
    af, bf = a0 + FEED[0], -FEED[1]/2
    a = lines([-GROUND[0]/2, GROUND[0]/2, a0, af, a0 + PLATE[0]], size)
    b = lines([-GROUND[1]/2, GROUND[1]/2, b0, -b0, bf, -bf], size)
    h = lines([0, HEIGHT], size)
    tri = []

    def patch(u, v, point):
        for i in range(len(u) - 1):
            for j in range(len(v) - 1):
                c = [point(u[i + di], v[j + dj]) for di, dj in ((0, 0), (1, 0), (1, 1), (0, 1))]
                tri.extend(([c[0], c[1], c[2]], [c[0], c[2], c[3]]))

    inside = lambda x, lo, hi: x[(x > lo - 1e-9) & (x < hi + 1e-9)]
    patch(a, b, lambda u, v: (u, v, 0.0))                                           # ground
    patch(inside(a, a0, a0 + PLATE[0]), inside(b, b0, -b0), lambda u, v: (u, v, HEIGHT))     # plate
    patch(inside(b, b0, -b0), h, lambda u, v: (a0, u, v))                           # short wall
    patch(inside(b, bf, -bf), h, lambda u, v: (af, u, v))                           # feed strip
    return np.array(tri), np.array([[af, bf, 0.0], [af, -bf, 0.0]])


def weld(tri, feed):
    """Shared vertices of the sheets tri: points P and edge mid-points (nt, 3, 3) in space, triangles T, sorted
    vertices on the feed line."""
    key = lambda q: tuple(np.round(q, 9))
    index = {}
    for q in tri.reshape(-1, 3):
        index.setdefault(key(q), len(index))
    T = np.array([[index[key(q)] for q in t] for t in tri])
    mid = np.stack([(tri[:, (l + 1) % 3] + tri[:, (l + 2) % 3])/2 for l in range(3)], 1)
    on = [i for q, i in index.items() if abs(q[0] - feed[0, 0]) < 1e-9 and q[2] == 0
          and feed[0, 1] - 1e-9 < q[1] < feed[1, 1] + 1e-9]
    return to_space(np.array(list(index))), T, to_space(mid), sorted(on)
