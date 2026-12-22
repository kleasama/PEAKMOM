"""Curved triangles from STL facets: nodes on the smooth surface (Hermite) or on a sphere or cylinder (snap),
watertight mid nodes with positive Jacobians.  facets: (tree of the facet centroids, vertices (nf, 3, 3))."""
import math

import numpy as np

from geometry import Mesh


def cross(V):
    """Area normals (m, 3) of triangles V (m, 3, 3), length twice the area."""
    return np.cross(V[:, 1] - V[:, 0], V[:, 2] - V[:, 0])


def jacobians(P, T, mid):
    """Curved area normal times the flat one (nt, 7) at vertices, mid points and centroid."""
    u = np.array([[0, 0], [1, 0], [0, 1], [.5, 0], [0, .5], [.5, .5], [1/3, 1/3]])
    a, b = Mesh(P, T, None, mid).tangents(np.repeat(np.arange(len(T)), len(u)), np.tile(u, (len(T), 1)))
    return np.einsum('ij,ij->i', np.cross(a, b), np.repeat(cross(P[T]), len(u), 0)).reshape(-1, len(u))


def _groups(key, o):
    """Runs of equal key in the order o."""
    return np.split(o, np.flatnonzero(key[o][1:] != key[o][:-1]) + 1)


def snap(x, to):
    """x on the sphere [c, r] or the cylinder [c, axis, r] of to, along the normal; to None: x."""
    if not to:
        return x
    if 'sphere' in to:
        c, r = np.asarray(to['sphere'][:3], float), to['sphere'][3]
        d = x - c
        return c + r*d/np.linalg.norm(d, axis=-1)[..., None]
    c, a, r = np.asarray(to['cylinder'][:3], float), np.asarray(to['cylinder'][3:6], float), to['cylinder'][6]
    a = a/np.linalg.norm(a)
    d = x - c
    t = (d @ a)[..., None]*a
    return c + t + r*(d - t)/np.linalg.norm(d - t, axis=-1)[..., None]


def _closest(x, V, idx):
    """Closest points to x (m, 3) on the triangles V[idx] (m, k); returns points and facet ids."""
    a, b, c = (V[idx, i] for i in range(3))                     # (m, k, 3)
    st = _bary(a, b, c, x[:, None])
    cand = [a + st[..., :1]*(b - a) + st[..., 1:]*(c - a)]
    inside = (st >= 0).all(-1) & (st.sum(-1) <= 1)
    for p, q in ((a, b), (b, c), (c, a)):                       # edges
        t = np.clip(np.einsum('mki,mki->mk', x[:, None] - p, q - p)/np.einsum('mki,mki->mk', q - p, q - p), 0, 1)
        cand.append(p + t[..., None]*(q - p))
    dist = np.stack([np.linalg.norm(x[:, None] - y, axis=-1) for y in cand], -1)
    dist[..., 0] = np.where(inside, dist[..., 0], np.inf)
    j = dist.reshape(len(x), -1).argmin(1)
    y = np.stack(cand, 2).reshape(len(x), -1, 3)[np.arange(len(x)), j]
    return y, idx[np.arange(len(x)), j//len(cand)]


def _bary(a, b, c, y):
    """Barycentric (s, t) of y in triangles (a, b, c) (any leading shape, last axis 3)."""
    e0, e1, d = b - a, c - a, y - a
    dot = lambda u, v: np.einsum('...i,...i->...', u, v)
    G = np.stack([np.stack([dot(u, v) for v in (e0, e1)], -1) for u in (e0, e1)], -2)
    return np.linalg.solve(G, np.stack([dot(d, u) for u in (e0, e1)], -1)[..., None])[..., 0]


def onto(x, facets, index=False, chunk=4096):
    """Closest points to x (m, 3) on the triangles facets (tree of centroids, (nf, 3, 3)); index: also the facet.
    Exact: candidates are all facets whose centroid lies within d + R of x (d: distance to the closest of the
    8 nearest facets, R: largest centroid-corner distance)."""
    tree, V = facets
    R = np.linalg.norm(V - V.mean(1, keepdims=True), axis=2).max()
    y, j = _closest(x, V, tree.query(x, min(8, len(V)))[1].reshape(len(x), -1))
    for s in range(0, len(x), chunk):
        xs = x[s:s + chunk]
        near = tree.query_ball_point(xs, np.linalg.norm(xs - y[s:s + chunk], axis=1) + R*(1 + 1e-9))
        L = max(map(len, near))
        idx = np.array([nb + nb[:1]*(L - len(nb)) for nb in near])
        y[s:s + chunk], j[s:s + chunk] = _closest(xs, V, idx)
    return (y, j) if index else y


def _corners(V, angle):
    """Unit normal at each facet corner (nf, 3, 3): angle-weighted normals of the facets at that vertex within
    angle of the facet's own normal (a sharper edge stays sharp)."""
    n = cross(V)
    n /= np.linalg.norm(n, axis=1)[:, None]
    e1, e2 = V[:, [1, 2, 0]] - V, V[:, [2, 0, 1]] - V
    w = np.arccos(np.clip(np.einsum('fci,fci->fc', e1, e2)/np.linalg.norm(e1, axis=2)/np.linalg.norm(e2, axis=2),
                          -1, 1))                              # corner angles
    _, vid = np.unique(np.round(V.reshape(-1, 3)/(np.ptp(V.reshape(-1, 3), 0).max() or 1), 9), axis=0,
                       return_inverse=True)
    vid = vid.ravel()
    out = np.zeros((len(vid), 3))
    cos = math.cos(angle)
    for c in _groups(vid, np.argsort(vid, kind='stable')):     # corners at one vertex
        f = c//3
        near = n[f] @ n[f].T >= cos
        out[c] = near @ (w.ravel()[c, None]*n[f])
    return (out/np.linalg.norm(out, axis=1)[:, None]).reshape(-1, 3, 3)


def _surface(x, facets, M):
    """Points x (m, 3) moved onto the smooth surface of an STL solid: the 6-node patch of the facet under x
    (corners, Hermite mids M of the facet edges)."""
    y, j = onto(x, facets, index=True)
    F = facets[1][j]
    st = _bary(F[:, 0], F[:, 1], F[:, 2], y)
    lam, m = np.column_stack([1 - st.sum(1), st]), M[j]
    pair = lam[:, [1, 2, 0]]*lam[:, [2, 0, 1]]                  # edge l opposite vertex l
    z = np.einsum('mc,mci->mi', lam*(2*lam - 1), F) + 4*np.einsum('mc,mci->mi', pair, m)
    far = np.linalg.norm(z - y, axis=1) > 0.1*np.linalg.norm(F[:, 1] - F[:, 0], axis=1)
    z[far] = y[far]                                             # a bad patch never moves a node far
    return z


def _normals(V, facets, Nc):
    """Unit normal at each corner of triangles V (m, 3, 3): Phong normal (Nc interpolated) on the facet under a
    point just inside the triangle, so a corner on a crease takes the normal of its own side."""
    q = (V + 1e-3*(V.mean(1, keepdims=True) - V)).reshape(-1, 3)
    y, j = onto(q, facets, index=True)
    F = facets[1][j]
    st = _bary(F[:, 0], F[:, 1], F[:, 2], y)
    N = np.einsum('mi,mij->mj', np.column_stack([1 - st.sum(1), st]), Nc[j])
    return (N/np.linalg.norm(N, axis=1)[:, None]).reshape(V.shape)


def _face_normals(P, T, label, facets, Nc, angle):
    """Corner normals (nt, 3, 3) of the triangles of the faces in Nc (_normals, then _unify); else zero."""
    N = np.zeros((len(T), 3, 3))
    for f in Nc:
        sel = label == f
        N[sel] = _normals(P[T[sel]], facets[f], Nc[f])
    return _unify(T, label, N, angle)


def _unify(T, label, N, angle):
    """One normal per vertex, face and smooth side: corners of a vertex in one face whose normals lie within
    angle of each other get their mean."""
    key = np.column_stack([T.ravel(), np.repeat(label, 3)])
    _, inv = np.unique(key, axis=0, return_inverse=True)
    inv, n = inv.ravel(), N.reshape(-1, 3)
    o = np.argsort(inv, kind='stable')
    o = o[np.linalg.norm(n[o], axis=1) > 0]                     # faces without normals (snapped) keep zeros
    out, cos = n.copy(), math.cos(angle)
    for c in _groups(inv, o):
        free = np.ones(len(c), bool)
        while free.any():
            i = np.argmax(free)
            grp = free & (n[c] @ n[c[i]] >= cos)
            grp[i] = True
            m = n[c[grp]].sum(0)
            out[c[grp]] = m/np.linalg.norm(m)
            free &= ~grp
    return out.reshape(N.shape)


def hermite(V, N):
    """Mid nodes (m, 3, 3) of triangles V on the smooth surface with corner normals N: quadratic Hermite curve
    of each edge, tangent to the planes of its end normals; offset at most 0.1 chord."""
    a, b, na, nb = V[:, [1, 2, 0]], V[:, [2, 0, 1]], N[:, [1, 2, 0]], N[:, [2, 0, 1]]
    nm = na + nb
    nm /= np.maximum(np.linalg.norm(nm, axis=2), 1e-300)[..., None]
    dot = lambda x, y: np.einsum('mli,mli->ml', x, y)
    with np.errstate(divide='ignore', invalid='ignore'):
        delta = (dot(b - a, nb)/dot(nm, nb) - dot(b - a, na)/dot(nm, na))/8
    cap = 0.1*np.linalg.norm(b - a, axis=2)
    return (a + b)/2 + np.clip(np.nan_to_num(delta, nan=0.0, posinf=0.0, neginf=0.0), -cap, cap)[..., None]*nm


def _shared(T, label, mid, chord, snapped):
    """One mid node per edge (watertight): of a snapped face if any, else the members' common value, else the
    chord midpoint (an edge between unsnapped faces or across a crease stays straight)."""
    key = np.sort(T[:, [[1, 2], [2, 0], [0, 1]]], axis=2).reshape(-1, 2)
    _, inv = np.unique(key, axis=0, return_inverse=True)
    inv = inv.ravel()
    lab, snp = np.repeat(label, 3), np.repeat(snapped[label], 3)
    m, c = mid.reshape(-1, 3), chord.reshape(-1, 3)
    o = np.lexsort((~snp, inv))                                 # per edge, snapped members first
    first = o[np.r_[True, inv[o][1:] != inv[o][:-1]]]
    pick = np.empty(inv.max() + 1, int)
    pick[inv[first]] = first
    mixed = np.zeros(inv.max() + 1, bool)
    tol = 1e-9*np.linalg.norm(np.ptp(c, 0))
    np.logical_or.at(mixed, inv, (lab != lab[pick[inv]]) | (np.linalg.norm(m - m[pick[inv]], axis=1) > tol))
    out = m[pick[inv]]
    straight = mixed[inv] & ~snp[pick[inv]]
    out[straight] = c[straight]
    return out.reshape(mid.shape)


def safe(P, T, label, mid, snapped):
    """Watertight mids (_shared); triangles with a curved Jacobian <= 0 (not flat-degenerate) get straight
    edges, until none is left or nothing changes."""
    V = P[T]
    chord = (V[:, [1, 2, 0]] + V[:, [2, 0, 1]])/2
    ok = np.linalg.norm(cross(V), axis=1) > 0
    key = np.sort(T[:, [[1, 2], [2, 0], [0, 1]]], axis=2)
    while True:
        mid = _shared(T, label, mid, chord, snapped)
        bad = ok & ~(jacobians(P, T, mid) > 0).all(1)
        flat = {tuple(k) for k in key[bad].reshape(-1, 2)}
        hit = np.array([tuple(k) in flat for k in key.reshape(-1, 2)]).reshape(-1, 3) & (mid != chord).any(2)
        if not hit.any():
            return mid
        mid[hit] = chord[hit]


def curved(P, T, label, facets, snaps, mode, angle):
    """Mid nodes (nt, 3, 3) of the mesh; face f: facets[f], snaps[f].  Faces without a snap take the Hermite
    surface (mode 'hermite'; their smooth nodes of P move onto it) or the STL facets (mode 'stl')."""
    if mode not in ('hermite', 'stl'):
        raise ValueError('mid: hermite or stl')
    free = [f for f, to in enumerate(snaps) if not to] if mode == 'hermite' else []
    Nc = {f: _corners(facets[f][1], angle) for f in free}
    if free:                                                    # smooth nodes onto the Phong surface
        n = _face_normals(P, T, label, facets, Nc, angle).reshape(-1, 3)
        node, lab = T.ravel(), np.repeat(label, 3)
        o = np.argsort(node, kind='stable')
        cut = np.r_[True, node[o][1:] != node[o][:-1]]
        first = np.repeat(o[cut], np.diff(np.flatnonzero(np.r_[cut, True])))
        bad = (lab[o] != lab[first]) | (np.linalg.norm(n[o] - n[first], axis=1) > 1e-12)
        rough = np.zeros(len(P), bool)
        rough[node[o][bad]] = True
        for f in free:
            v = np.unique(T[label == f])
            v = v[~rough[v]]
            P[v] = _surface(P[v], facets[f], hermite(facets[f][1], Nc[f]))
    V = P[T]
    mid = (V[:, [1, 2, 0]] + V[:, [2, 0, 1]])/2
    for f, to in enumerate(snaps):
        sel = label == f
        if to:
            mid[sel] = snap(mid[sel], to)
        elif mode == 'stl':
            mid[sel] = onto(mid[sel].reshape(-1, 3), facets[f]).reshape(-1, 3, 3)
    if free:
        herm = np.isin(label, free)
        N = _face_normals(P, T, label, facets, Nc, angle)       # after the node move
        mid[herm] = hermite(V[herm], N[herm])
    return safe(P, T, label, mid, np.array([bool(to) for to in snaps]))
