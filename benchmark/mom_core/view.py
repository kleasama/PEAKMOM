"""Mesh view of engine surfaces (Matplotlib 3D): flat or 6-node curved triangles, one colour per part.

    draw(ax, model)                          one part per face of a Model
    draw(ax, [(S, 'ground', mask), ...])     surfaces, labels, optional triangle masks
    draw(ax, model, cut=(0, -1, 0))          without the triangles on the -y side (nested surfaces)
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
    Returns the number of triangles drawn per part."""
    from matplotlib.patches import Patch
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    if hasattr(parts, 'parts'):
        flat = [(S, F, lab == j if lab is not None else None) for S, faces, lab in parts.parts
                for j, F in enumerate(faces)]
        parts = [(S, f'face {i}: {F.kind}') + (() if m is None else (m,)) for i, (S, F, m) in enumerate(flat)]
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
    ax.add_collection3d(Poly3DCollection(polys, facecolors=cols, alpha=alpha, edgecolors='k', linewidths=0.2))
    pts = [np.concatenate(polys)]
    X = np.concatenate(pts)
    lo, hi = X.min(0), X.max(0)
    c, h = (lo + hi)/2, (hi - lo).max()/2
    ax.set(xlim=(c[0] - h, c[0] + h), ylim=(c[1] - h, c[1] + h), zlim=(c[2] - h, c[2] + h))
    ax.set_box_aspect((1, 1, 1))
    ax.set_axis_off()
    if legend:
        ax.legend(handles=handles, fontsize=8, loc='upper left')
    return count
