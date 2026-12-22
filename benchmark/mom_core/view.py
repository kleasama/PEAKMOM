"""Mesh view of engine surfaces (Matplotlib 3D): flat or 6-node curved triangles, one colour per part.

    draw(ax, model)                          one part per face of a Model
    draw(ax, [(S, 'ground', mask), ...])     surfaces, labels, optional triangle masks
    draw(ax, model, cut=(0, -1, 0))          without the triangles on the -y side (nested surfaces)
    current(ax, model, x)                    |J| in dB of its maximum
"""
import numpy as np

COLOURS = ('#4c78a8', '#f58518', '#54a24b', '#e45756', '#72b7b2', '#b279a2', '#eeca3b', '#9d755d')


def polygons(S, n=4):
    """Outline of each triangle (nt, 3, 3) flat or (nt, 3 n, 3) curved: each quadratic edge at n points."""
    if not S.curved:
        return S.x.reshape(S.nt, 3, 3)
    X = S.x.reshape(S.nt, 6, 3)
    t = (np.arange(n)/n)[None, :, None]
    out = []
    for l in range(3):                                   # edge l -> l + 1; its mid node faces vertex l + 2
        a, b, m = X[:, l, None], X[:, (l + 1) % 3, None], X[:, 3 + (l + 2) % 3, None]
        out.append(a*(1 - t)*(1 - 2*t) + 4*m*t*(1 - t) + b*t*(2*t - 1))
    return np.concatenate(out, 1)


def draw(ax, parts, cut=None, alpha=0.7, legend=True):
    """Draws parts on a 3D axes: a Model or [(S, label[, mask])]; cut d: drops triangles with centroid . d > 0.
    legend: False, True or a dict of ax.legend options.  Returns the number of triangles drawn per part."""
    from matplotlib.patches import Patch
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    if hasattr(parts, 'parts'):
        flat = [(S, F, lab == j if lab is not None else None) for S, faces, lab in parts.parts
                for j, F in enumerate(faces)]
        parts = [(S, f'face {i}: {F.type}') + (() if m is None else (m,)) for i, (S, F, m) in enumerate(flat)]
    polys, cols, handles, count = [], [], [], []
    for i, part in enumerate(parts):
        S, label = part[:2]
        keep = np.ones(S.nt, bool) if len(part) < 3 else np.asarray(part[2], bool)
        P = polygons(S)
        if cut is not None:
            keep &= P.mean(1) @ np.asarray(cut, float) <= 0
        P, c = P[keep], COLOURS[i % len(COLOURS)]
        polys += list(P)
        cols += [c]*len(P)
        handles.append(Patch(color=c, label=f'{label} ({len(P)})'))
        count.append(len(P))
    ax.add_collection3d(Poly3DCollection(polys, facecolors=cols, alpha=alpha, edgecolors='k', linewidths=0.2,
                                         rasterized=True))
    _box(ax, np.concatenate(polys))
    if legend:
        ax.legend(handles=handles, **{'fontsize': 8, 'loc': 'upper left', **(legend if legend is not True else {})})
    return count


def _box(ax, X):
    """Equal axes around the points X, no frame."""
    lo, hi = X.min(0), X.max(0)
    c, h = (lo + hi)/2, (hi - lo).max()/2
    ax.set(xlim=(c[0] - h, c[0] + h), ylim=(c[1] - h, c[1] + h), zlim=(c[2] - h, c[2] + h))
    ax.set_box_aspect((1, 1, 1))
    ax.set_axis_off()


def density(model, x, r=0):
    """Surface of region r and |J| (nt,) at the triangle centroids (inputs of Model.currents)."""
    from model import _curved_frame
    from rt import RT, physical
    S, J, _ = model.currents(x, r)
    J, u = J.reshape(S.nt, S.nbf), np.array([[1/3, 1/3]])
    val, jac = RT(S.p).eval(u)
    if S.curved:                                         # Piola map with the tangents at u
        _, a, b = _curved_frame(S.x, u)
        c = np.einsum('ta,anc->tc', J, val)
        f = (c[:, :1]*a[:, 0] + c[:, 1:]*b[:, 0])/np.linalg.norm(np.cross(a[:, 0], b[:, 0]), axis=1)[:, None]
    else:
        f = np.einsum('ta,tanc->tc', J, physical(S.x.reshape(-1, 3, 3), val, jac, S.nbf, S.p)[0])
    return S, np.linalg.norm(f, axis=1)


def current(ax, model, x, r=0, floor=-40):
    """Draws |J| of density in dB of its maximum (floor at the bottom); returns the mappable for a colour bar."""
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    S, v = density(model, x, r)
    P = polygons(S)
    c = Poly3DCollection(list(P), cmap='Blues', edgecolors='none', rasterized=True)
    c.set_array(20*np.log10(np.maximum(v/(v.max() or 1), 10**(floor/20))))
    c.set_clim(floor, 0)
    ax.add_collection3d(c)
    _box(ax, P.reshape(-1, 3))
    return c
