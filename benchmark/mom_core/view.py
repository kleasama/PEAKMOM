"""Mesh view of engine surfaces (Matplotlib 3D): flat or 6-node curved triangles, one colour per part.

    draw(ax, model)                          one part per face of a Model
    draw(ax, [(S, 'ground', mask), ...])     surfaces, labels, optional triangle masks
    draw(ax, model, cut=(0, -1, 0))          without the triangles on the -y side (nested surfaces)
    current(ax, sample(model, x), phase=90)  current at wt = 90 deg: arrows and colour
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


def split(nt, n=None):
    """n^2 equal parts of the reference triangle: corners (3 n^2, 2), centroids (n^2, 2).  n None: about 16 000 parts
    of nt triangles, n <= 12."""
    n = n or int(np.clip(np.sqrt(16000/nt), 1, 12))
    q = np.array([[(i, j), (i + 1, j), (i, j + 1)] for i in range(n) for j in range(n - i)]
                 + [[(i + 1, j + 1), (i, j + 1), (i + 1, j)] for i in range(n) for j in range(n - 1 - i)])/n
    return q.reshape(-1, 2), q.mean(1)


def sample(model, x, r=0, n=None):
    """Electric current of region r on the parts of split: corners (m, 3, 3), centroids (m, 3), J (m, 3), complex,
    e^{-iwt} (x: solution vector)."""
    from geometry import monomials
    from model import _curved_frame
    from rt import RT, physical
    S, J, _ = model.currents(x, r)
    J = J.reshape(S.nt, S.nbf)
    w, u = split(S.nt, n)
    val, jac = RT(S.p).eval(u)
    u = np.concatenate([w, u])                               # corners, then centroids
    if S.curved:                                             # Piola map with the tangents at u
        c, a, b = _curved_frame(S.x, u[len(w):])
        X = np.einsum('qm,tmc->tqc', monomials(u, 2), c)
        f = np.einsum('ta,anc->tnc', J, val)
        f = (f[..., :1]*a + f[..., 1:]*b)/np.linalg.norm(np.cross(a, b), axis=2)[..., None]
    else:
        V = S.x.reshape(-1, 3, 3)
        X = V[:, None, 0] + np.einsum('qe,tec->tqc', u, V[:, 1:] - V[:, :1])
        f = np.einsum('ta,tanc->tnc', J, physical(V, val, jac, S.nbf, S.p)[0])
    return X[:, :len(w)].reshape(-1, 3, 3), X[:, len(w):].reshape(-1, 3), f.reshape(-1, 3)


def instant(J, phase=0):
    """Current at the time wt = phase [deg]: Re(J e^{-i phase})."""
    return (J*np.exp(-1j*np.radians(phase))).real


def _spread(c, d, order):
    """Points of c in the given order, each at least d from those before it."""
    out = np.empty((0, 3))
    keep = []
    for i in order:
        if not len(out) or ((out - c[i])**2).sum(1).min() >= d*d:
            keep.append(i)
            out = np.vstack([out, c[i]])
    return np.array(keep, int)


def _arrows(c, v, nrm, size):
    """Flat arrows (na, 7, 3) in the surface: centres c, vectors v, unit normals nrm, length size (na,)."""
    t = v/np.linalg.norm(v, axis=1)[:, None]
    s = np.cross(nrm, t)
    along = np.array([-0.5, 0.05, 0.05, 0.5, 0.05, 0.05, -0.5])
    across = np.array([-0.06, -0.06, -0.24, 0, 0.24, 0.06, 0.06])
    return c[:, None] + size[:, None, None]*(along[None, :, None]*t[:, None] + across[None, :, None]*s[:, None])


def current(ax, parts, phase=0, elev=20, azim=None, arrows=260):
    """Draws the current of parts = (corners, centroids, J) of sample at wt = phase [deg].  Colour: |J(t)| over its
    maximum on the surface; the scale ends at the 99 % area quantile, so edge peaks do not darken the rest.  Arrows:
    along J(t), length by the root of |J(t)|, none below 3 % of the scale.  azim None: from the side of the strongest
    current.  Returns the mappable for a colour bar (extend='max')."""
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    P, c, J = parts
    J = instant(J, phase)
    v = np.linalg.norm(J, axis=1)
    v = v/(v.max() or 1)
    nrm = np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0])
    area = np.linalg.norm(nrm, axis=1)/2
    nrm /= 2*area[:, None]
    o = np.argsort(v)
    top = v[o][np.searchsorted(np.cumsum(area[o]), 0.99*area.sum())] or 1
    d = np.sqrt(area.sum()/arrows)
    if azim is None:
        q = (area*v*v) @ (c - (area @ c)/area.sum())
        azim = np.degrees(np.arctan2(q[1], q[0])) + 30       # 30 deg off: the strongest part is not face on
    e, a = np.radians((elev, azim))
    eye = np.array([np.cos(e)*np.cos(a), np.cos(e)*np.sin(a), np.sin(e)])
    k = _spread(c, d, np.flatnonzero((v > 0.03*top) & (np.abs(nrm @ eye) > 0.15)))
    A = _arrows(c[k], J[k], nrm[k], 1.15*d*np.sqrt(np.minimum(v[k]/top, 1)))
    A += 0.5*d*eye                                           # over their triangles; no shift in this projection
    # triangles padded to 7 corners: Matplotlib fills the gaps of unequal polygons with uninitialised numbers
    m = Poly3DCollection(np.concatenate([P[:, [0, 1, 2, 2, 2, 2, 2]], A]), rasterized=True)
    m.set_cmap('magma')
    m.set_clim(0, top)
    face = m.to_rgba(v)
    m.set_facecolor(np.vstack([face, np.ones((len(A), 4))]))                    # white, black edge
    m.set_edgecolor(np.vstack([face, np.tile([0, 0, 0, 1.0], (len(A), 1))]))
    m.set_linewidth(0.4)
    ax.add_collection3d(m)
    _box(ax, P.reshape(-1, 3))
    ax.set_proj_type('ortho')
    ax.view_init(elev=elev, azim=azim)
    return m
