"""STL to case: gmsh remeshes each named STL solid (one solid = one face) at h = lambda/n; flat or curved
(order 2) triangles; ports on the line where two faces meet; checks.  Needs gmsh and SciPy.

    c, rows = mesh(spec, folder); c.write(path)        spec: dict as below; folder: STL paths base

spec: stl (file or list); k0; p; curved; n (elements per wavelength); angle (feature angle, deg); mid
('hermite': smooth surface from the STL normals, default; 'stl': on the facets);
regions [{name, eps, mu}] (region 0: outside);
faces {solid: {type, plus, minus, ie, alpha, law, h, edge, snap}}: plus, minus are a region index or name (plus: side
of the STL normal); h is the element size (default lambda/n); edge is the size at the edges of the face (rim,
creases, lines where faces meet), it grows with slope 1 to h (default: h); snap {"sphere": [cx, cy, cz, r]} or
{"cylinder": [cx, cy, cz, ax, ay, az, r]} puts the nodes on it;
ports [{name, faces: [a, b], nu, V, load}]: on an interface a Gap, on a sheet a Feed (current from a to b).
"""
import argparse
import json
import math
import os
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import case as ca                   # noqa: E402
import model as mo                  # noqa: E402
from geometry import Mesh           # noqa: E402

FACE = dict(type='PEN', plus=0, minus=-1, ie=None, alpha=0.5, law=None)     # ie None: first of model.IES


def write_stl(path, solids):
    """ASCII STL of named solids {name: triangles (nt, 3, 3)}; vertex order gives the normal."""
    with open(path, 'w') as f:
        for name, V in solids.items():
            f.write('solid %s\n' % name)
            for t in np.asarray(V, float):
                n = np.cross(t[1] - t[0], t[2] - t[0])
                f.write(' facet normal %.17g %.17g %.17g\n  outer loop\n' % tuple(n/np.linalg.norm(n))
                        + ''.join('   vertex %.17g %.17g %.17g\n' % tuple(q) for q in t) + '  endloop\n endfacet\n')
            f.write('endsolid %s\n' % name)


def _region(spec, r):
    return r if isinstance(r, int) else [R['name'] for R in spec['regions']].index(r)


def _snap(x, snap):
    """x on the sphere [c, r] or the cylinder [c, axis, r] of snap, along the normal."""
    if not snap:
        return x
    if 'sphere' in snap:
        c, r = np.asarray(snap['sphere'][:3], float), snap['sphere'][3]
        d = x - c
        return c + r*d/np.linalg.norm(d, axis=-1)[..., None]
    c, a, r = np.asarray(snap['cylinder'][:3], float), np.asarray(snap['cylinder'][3:6], float), snap['cylinder'][6]
    a = a/np.linalg.norm(a)
    d = x - c
    t = (d @ a)[..., None]*a
    return c + t + r*(d - t)/np.linalg.norm(d - t, axis=-1)[..., None]


def mesh(spec, folder='.'):
    """Case and check rows of spec."""
    import gmsh
    from scipy.spatial import cKDTree
    s = dict(dict(p=1, curved=False, n=10, angle=40, ports=[], mid='hermite'), **spec)
    faces = {k: dict(FACE, **v) for k, v in s['faces'].items()}
    for F in faces.values():
        F['plus'], F['minus'] = _region(s, F['plus']), _region(s, F['minus'])
        F['ie'] = F['ie'] or mo.IES[F['type']][0]
    names = list(faces)
    k = [mo.medium(s['k0'], complex(R['eps']), complex(R.get('mu', 1)))[0] for R in s['regions']]
    h = {f: F.get('h') or min(2*math.pi/k[r].real/s['n'] for r in (F['plus'], F['minus']) if r >= 0)
         for f, F in faces.items()}
    gmsh.initialize(['', '-nopopup'])
    try:
        gmsh.option.setNumber('General.Terminal', 0)
        for f in [s['stl']] if isinstance(s['stl'], str) else s['stl']:
            gmsh.merge(os.path.join(folder, f))
        src, stl = {}, {}                                       # solid: centroid tree, facet normals; facets
        for _, t in gmsh.model.getEntities(2):
            name = gmsh.model.getEntityName(2, t)
            if name not in faces:
                raise ValueError('solid %r has no face entry' % name)
            V = _triangles(gmsh, t)
            src[name] = (cKDTree(V.mean(1)), np.cross(V[:, 1] - V[:, 0], V[:, 2] - V[:, 0]))
            stl[name] = (src[name][0], V)
        if set(src) != set(faces):
            raise ValueError('faces without a solid: %s' % sorted(set(faces) - set(src)))
        gmsh.model.mesh.removeDuplicateNodes()
        gmsh.model.mesh.createTopology()                       # keeps the solid boundaries
        gmsh.model.mesh.classifySurfaces(math.radians(s['angle']), True, True, math.pi)
        owner = {}
        for _, t in gmsh.model.getEntities(2):                 # patch -> solid by its old facets
            c = _triangles(gmsh, t).mean(1)
            d = {nm: src[nm][0].query(c)[0].max() for nm in names}
            owner[t] = min(d, key=d.get)
        real = _split(gmsh, owner, math.radians(s['angle']))
        gmsh.model.mesh.createGeometry()
        _grade(gmsh, real, owner, {f: F.get('edge') for f, F in faces.items()})
        hs = {(2, t): h[f] for t, f in owner.items()}
        for dim in (1, 0):
            for _, t in gmsh.model.getEntities(dim):
                up = gmsh.model.getAdjacencies(dim, t)[0]
                hs[(dim, t)] = min(hs[(dim + 1, u)] for u in up) if len(up) else min(h.values())
        gmsh.model.mesh.setSizeCallback(lambda dim, tag, x, y, z, lc: min(hs.get((dim, tag), lc), lc))
        for o in ('MeshSizeFromPoints', 'MeshSizeFromCurvature', 'MeshSizeExtendFromBoundary'):
            gmsh.option.setNumber('Mesh.' + o, 0)
        gmsh.model.mesh.generate(2)
        tag, xyz, _ = gmsh.model.mesh.getNodes()
        X = xyz.reshape(-1, 3)
        index = np.zeros(int(tag.max()) + 1, np.int64)
        index[tag] = np.arange(len(tag))
        T, label = [], []
        for f, nm in enumerate(names):
            for t in (t for t, o in owner.items() if o == nm):
                _, et, nodes = gmsh.model.mesh.getElements(2, t)
                if len(et):
                    T.append(index[nodes[0]].reshape(-1, 3))
                    label.append(np.full(len(T[-1]), f))
    finally:
        gmsh.finalize()
    T, label = np.concatenate(T), np.concatenate(label)
    for f, nm in enumerate(names):                              # normal to plus: the side of the STL normal
        sel = np.flatnonzero(label == f)
        V = X[T[sel, :3]]
        n = np.cross(V[:, 1] - V[:, 0], V[:, 2] - V[:, 0])
        _, j = _onto(V.mean(1), stl[nm], index=True)                  # facet under the centroid
        flip = sel[np.einsum('ij,ij->i', n, src[nm][1][j]) < 0]
        T[flip, 1:3] = T[flip, 2:0:-1]
    used = np.unique(T[:, :3])
    new = np.zeros(len(X), np.int64)
    new[used] = np.arange(len(used))
    P, T3 = X[used], new[T[:, :3]]
    for f, nm in enumerate(names):                              # snap vertices
        v = np.unique(T3[label == f])
        P[v] = _snap(P[v], faces[nm].get('snap'))
    mid, ang = None, math.radians(s['angle'])
    if s['curved']:                                             # mid nodes: snap, STL facets or Hermite
        if s['mid'] not in ('hermite', 'stl'):
            raise ValueError('mid: hermite or stl')
        free = [f for f, nm in enumerate(names) if not faces[nm].get('snap')] if s['mid'] == 'hermite' else []
        Nc = {f: _corners(stl[names[f]][1], ang) for f in free}
        if free:                                                # smooth nodes onto the Phong surface
            N = _face_normals(P, T3, label, free, stl, names, Nc, ang)
            node = T3.ravel()
            lab, n = np.repeat(label, 3), N.reshape(-1, 3)
            o = np.argsort(node, kind='stable')
            cut = np.r_[True, node[o][1:] != node[o][:-1]]
            first = np.repeat(o[cut], np.diff(np.flatnonzero(np.r_[cut, True])))
            bad = (lab[o] != lab[first]) | (np.linalg.norm(n[o] - n[first], axis=1) > 1e-12)
            rough = np.zeros(len(P), bool)
            rough[node[o][bad]] = True
            for f in free:
                v = np.unique(T3[label == f])
                v = v[~rough[v]]
                P[v] = _surface(P[v], stl[names[f]], _hermite(stl[names[f]][1], Nc[f]))
        V = P[T3]
        mid = (V[:, [1, 2, 0]] + V[:, [2, 0, 1]])/2
        for f, nm in enumerate(names):
            sel = label == f
            snap = faces[nm].get('snap')
            if snap:
                mid[sel] = _snap(mid[sel], snap)
            elif s['mid'] == 'stl':
                mid[sel] = _onto(mid[sel].reshape(-1, 3), stl[nm]).reshape(-1, 3, 3)
        if free:
            herm = np.isin(label, free)
            N = _face_normals(P, T3, label, free, stl, names, Nc, ang)       # after the node move
            mid[herm] = _hermite(V[herm], N[herm])
        mid = _safe(P, T3, label, mid, np.array([bool(faces[nm].get('snap')) for nm in names]))
    T = T3
    regions = [dict(name=R['name'], eps=complex(R['eps']), mu=complex(R.get('mu', 1))) for R in s['regions']]
    fl = [dict({q: F[q] for q in FACE}, name=nm) for nm, F in faces.items()]
    ports = [_port(P, T, label, names, q) for q in s['ports']]
    c = ca.Case(P, T, label, s['k0'], s['p'], regions, fl, ports, mid)
    return c, check(c, s['n'])


def _triangles(gmsh, t):
    """Vertices (nt, 3, 3) of the triangles of surface t (corner nodes of each element)."""
    _, et, nodes = gmsh.model.mesh.getElements(2, t)
    tag, xyz, _ = gmsh.model.mesh.getNodes()
    X = np.zeros((int(tag.max()) + 1, 3))
    X[tag] = xyz.reshape(-1, 3)
    return X[nodes[0]].reshape(len(et[0]), -1, 3)[:, :3]


def _split(gmsh, owner, angle):
    """Points at the corners of the patch boundaries: nodes where a curve turns by more than angle, except on the
    seams that classifySurfaces puts on smooth surfaces.  owner: patch -> solid.  No corner: model unchanged.
    Returns the curves that are not seams."""
    model = gmsh.model
    tag, xyz, _ = model.mesh.getNodes()
    X = np.zeros((int(tag.max()) + 1, 3))
    X[tag] = xyz.reshape(-1, 3)
    unit = lambda v: v/np.linalg.norm(v, axis=-1)[..., None]
    tri = {t: model.mesh.getElements(2, t)[2][0].reshape(-1, 3).astype(int) for t in owner}
    T = np.concatenate(list(tri.values()))
    lab = np.repeat(list(owner.values()), [len(q) for q in tri.values()])
    n = unit(np.cross(X[T[:, 1]] - X[T[:, 0]], X[T[:, 2]] - X[T[:, 0]]))
    key = lambda e: e.min(1)*len(X) + e.max(1)
    k = key(T[:, [[1, 2], [2, 0], [0, 1]]].reshape(-1, 2))
    o = np.argsort(k)
    k, f, cos = k[o], o//3, math.cos(angle)
    curve, corner, edge = {}, {}, {}
    for _, t in model.getEntities(1):
        e = model.mesh.getElements(1, t)[2][0].reshape(-1, 2).astype(int)
        i, j = np.searchsorted(k, key(e)), np.searchsorted(k, key(e), 'right') - 1       # facets f[i:j + 1] at e
        real = (j - i != 1) | (lab[f[i]] != lab[f[j]]) | (np.einsum('ij,ij->i', n[f[i]], n[f[j]]) < cos)
        edge[t] = real.mean() > 0.5
        d = unit(X[e[:, 1]] - X[e[:, 0]])
        turn = np.einsum('ij,ij->i', d[:-1], d[1:]) < cos
        curve[t], corner[t] = e, np.flatnonzero(turn & (real[:-1] | real[1:])) + 1
    if not any(map(len, corner.values())):
        return [t for t in curve if edge[t]]
    points = {t: int(model.mesh.getNodes(0, t)[0][0]) for _, t in model.getEntities(0)}
    bound = {t: [c for _, c in model.getBoundary([(2, t)], combined=False)] for t in owner}
    inner = {t: {c for d, c in model.mesh.getEmbedded(2, t) if d == 1} for t in owner}        # a face meets t inside
    model.add('split')
    at, pieces = {}, {}

    def point(n):
        if n not in at:
            at[n] = model.addDiscreteEntity(0)
            model.mesh.addNodes(0, at[n], [n], X[n])
            model.mesh.addElementsByType(at[n], 15, [], [n])
        return at[n]

    for n in points.values():
        point(n)
    for t, e in curve.items():
        pieces[t] = []
        for q in np.split(e, corner[t]):
            c = model.addDiscreteEntity(1, -1, [point(int(q[0, 0])), point(int(q[-1, 1]))])
            model.mesh.addNodes(1, c, q[1:, 0], X[q[1:, 0]].ravel())
            model.mesh.addElementsByType(c, 1, [], q.ravel())
            pieces[t].append(c)
    done = np.unique(np.concatenate([e.ravel() for e in curve.values()]))
    for t, q in tri.items():
        model.addDiscreteEntity(2, t, [int(np.sign(c))*b for c in bound[t] for b in pieces[abs(c)]])
        v = np.setdiff1d(q, done)
        model.mesh.addNodes(2, t, v, X[v].ravel())
        model.mesh.addElementsByType(t, 2, [], q.ravel())
        if inner[t]:
            model.mesh.embed(1, [b for c in inner[t] for b in pieces[c]], 2, t)
    return [c for t in curve if edge[t] for c in pieces[t]]


def _grade(gmsh, curves, owner, edge):
    """Background size e + d at the distance d from the curves; e: least edge size {solid: size} of the faces at the
    curve."""
    least, at = {}, {}
    for t, f in owner.items():
        if edge[f]:
            for d, c in gmsh.model.getBoundary([(2, t)], oriented=False) + gmsh.model.mesh.getEmbedded(2, t):
                if d == 1:
                    least[c] = min(edge[f], least.get(c, edge[f]))
    for c in sorted(set(curves) & set(least)):
        at.setdefault(least[c], []).append(c)
    if not at:
        return
    field, size = gmsh.model.mesh.field, []
    for e, cs in at.items():
        d = field.add('Distance')
        field.setNumbers(d, 'CurvesList', cs)
        box = np.array([gmsh.model.getBoundingBox(1, c) for c in cs])
        length = np.linalg.norm(box[:, 3:] - box[:, :3], axis=1).max()
        field.setNumber(d, 'Sampling', math.ceil(4*length/e))
        size.append(field.add('MathEval'))
        field.setString(size[-1], 'F', '%.17g + F%d' % (e, d))
    m = field.add('Min')
    field.setNumbers(m, 'FieldsList', size)
    field.setAsBackgroundMesh(m)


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


def _onto(x, facets, index=False, chunk=4096):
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
    n = np.cross(V[:, 1] - V[:, 0], V[:, 2] - V[:, 0])
    n /= np.linalg.norm(n, axis=1)[:, None]
    e1, e2 = V[:, [1, 2, 0]] - V, V[:, [2, 0, 1]] - V
    w = np.arccos(np.clip(np.einsum('fci,fci->fc', e1, e2)/np.linalg.norm(e1, axis=2)/np.linalg.norm(e2, axis=2),
                          -1, 1))                              # corner angles
    _, vid = np.unique(np.round(V.reshape(-1, 3)/(np.ptp(V.reshape(-1, 3), 0).max() or 1), 9), axis=0,
                       return_inverse=True)
    vid = vid.ravel()
    o = np.argsort(vid, kind='stable')
    cut = np.flatnonzero(np.r_[True, vid[o][1:] != vid[o][:-1], True])
    out = np.zeros((len(vid), 3))
    cos = math.cos(angle)
    for i0, i1 in zip(cut[:-1], cut[1:]):
        c = o[i0:i1]                                            # corners at one vertex
        f = c//3
        near = n[f] @ n[f].T >= cos
        out[c] = near @ (w.ravel()[c, None]*n[f])
    return (out/np.linalg.norm(out, axis=1)[:, None]).reshape(-1, 3, 3)


def _surface(x, facets, M):
    """Points x (m, 3) moved onto the smooth surface of an STL solid: the 6-node patch of the facet under x
    (corners, Hermite mids M of the facet edges)."""
    y, j = _onto(x, facets, index=True)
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
    y, j = _onto(q, facets, index=True)
    F = facets[1][j]
    st = _bary(F[:, 0], F[:, 1], F[:, 2], y)
    N = np.einsum('mi,mij->mj', np.column_stack([1 - st.sum(1), st]), Nc[j])
    return (N/np.linalg.norm(N, axis=1)[:, None]).reshape(V.shape)


def _face_normals(P, T, label, free, stl, names, Nc, angle):
    """Corner normals (nt, 3, 3) of the triangles of faces free (_normals, then _unify)."""
    N = np.zeros((len(T), 3, 3))
    for f in free:
        sel = label == f
        N[sel] = _normals(P[T[sel]], stl[names[f]], Nc[f])
    return _unify(T, label, N, angle)


def _unify(T, label, N, angle):
    """One normal per vertex, face and smooth side: corners of a vertex in one face whose normals lie within
    angle of each other get their mean."""
    key = np.column_stack([T.ravel(), np.repeat(label, 3)])
    _, inv = np.unique(key, axis=0, return_inverse=True)
    inv, n = inv.ravel(), N.reshape(-1, 3)
    o = np.argsort(inv, kind='stable')
    o = o[np.linalg.norm(n[o], axis=1) > 0]                     # faces without normals (snapped) keep zeros
    cut = np.flatnonzero(np.r_[True, inv[o][1:] != inv[o][:-1], True])
    out, cos = n.copy(), math.cos(angle)
    for i0, i1 in zip(cut[:-1], cut[1:]):
        c = o[i0:i1]
        free = np.ones(len(c), bool)
        while free.any():
            i = np.argmax(free)
            grp = free & (n[c] @ n[c[i]] >= cos)
            grp[i] = True
            m = n[c[grp]].sum(0)
            out[c[grp]] = m/np.linalg.norm(m)
            free &= ~grp
    return out.reshape(N.shape)


def _hermite(V, N):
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


def _safe(P, T, label, mid, snapped):
    """Watertight mids (_shared); triangles with a curved Jacobian <= 0 (not flat-degenerate) get straight
    edges, until none is left or nothing changes."""
    V = P[T]
    chord = (V[:, [1, 2, 0]] + V[:, [2, 0, 1]])/2
    cr = np.cross(V[:, 1] - V[:, 0], V[:, 2] - V[:, 0])
    u = np.array([[0, 0], [1, 0], [0, 1], [.5, 0], [0, .5], [.5, .5], [1/3, 1/3]])
    t = np.repeat(np.arange(len(T)), len(u))
    ok = np.linalg.norm(cr, axis=1) > 0
    key = np.sort(T[:, [[1, 2], [2, 0], [0, 1]]], axis=2)
    while True:
        mid = _shared(T, label, mid, chord, snapped)
        a, b = Mesh(P, T, None, mid).tangents(t, np.tile(u, (len(T), 1)))
        J = np.einsum('ij,ij->i', np.cross(a, b), np.repeat(cr, len(u), 0)).reshape(-1, len(u))
        bad = ok & ~(J > 0).all(1)
        flat = {tuple(k) for k in key[bad].reshape(-1, 2)}
        hit = np.array([tuple(k) in flat for k in key.reshape(-1, 2)]).reshape(-1, 3) & (mid != chord).any(2)
        if not hit.any():
            return mid
        mid[hit] = chord[hit]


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


def _port(P, T, label, names, q):
    """Port of spec q: vertices on edges between faces q['faces']; ends a, b."""
    a, b = (names.index(f) for f in q['faces'])
    e = {}
    for f in (a, b):
        for t in T[label == f]:
            for u, v in ((t[1], t[2]), (t[2], t[0]), (t[0], t[1])):
                e.setdefault((min(u, v), max(u, v)), set()).add(f)
    cut = np.array([key for key, fs in e.items() if fs == {a, b}])
    if not len(cut):
        raise ValueError('port %s: faces do not meet' % q['name'])
    v, n = np.unique(cut, return_counts=True)
    ends = v[n == 1]
    return dict(name=q['name'], nu=list(map(float, q.get('nu', (0, 0, 1)))), V=q.get('V', 1.0), ng=q.get('ng', 12),
                faces=[a, b], verts=v, load=None if q.get('load') is None else str(complex(q['load'])),
                ab=P[ends[:2]] if len(ends) >= 2 else P[cut[0]])


def check(c, n=10):
    """Rows (check, value, fatal) of case c; n elements per wavelength."""
    V = c.P[c.T]
    cr = np.cross(V[:, 1] - V[:, 0], V[:, 2] - V[:, 0])
    area = np.linalg.norm(cr, axis=1)/2
    rows = [('zero-area triangles', int(np.sum(area < 1e-12*area.max())), True)]
    from scipy.spatial import cKDTree
    rows.append(('duplicate nodes', len(cKDTree(c.P).query_pairs(1e-9*np.ptp(c.P, 0).max())), True))
    e = c.T[:, [[1, 2], [2, 0], [0, 1]]].reshape(-1, 2)
    f3 = np.repeat(c.label, 3)
    same = 0
    for f in range(len(c.faces)):
        d = e[f3 == f]
        _, k = np.unique(d, axis=0, return_counts=True)
        same += int(np.sum(k > 1))
    rows.append(('edges twice in one direction', same, True))
    odd = 0
    for r in range(len(c.regions)):
        on = [f for f, F in enumerate(c.faces) if F['plus'] != F['minus'] and r in (F['plus'], F['minus'])]
        _, k = np.unique(np.sort(e[np.isin(f3, on)], 1), axis=0, return_counts=True)
        odd += int(np.sum(k % 2))
    rows.append(('open region boundary edges', odd, True))
    rows.append(('junction edges between parts', len(c.junctions()), False))
    ell = np.linalg.norm(V[:, [2, 0, 1]] - V[:, [1, 2, 0]], axis=2)
    ang = np.degrees(np.arcsin(np.clip(2*area[:, None]/(ell.max(1)[:, None]*ell), 0, 1)))
    rows.append(('min angle deg', round(float(ang.min()), 1), False))
    k = [mo.medium(c.k0, R['eps'], R['mu'])[0].real for R in c.regions]
    lam = np.array([min(2*np.pi/k[r] for r in (F['plus'], F['minus']) if r >= 0) for F in c.faces])
    rows.append(('max edge / (lambda/n)', round(float((ell.max(1)/(lam[c.label]/n)).max()), 2), False))
    if c.mid is not None:
        m = Mesh(c.P, c.T, None, c.mid)
        u = np.array([[0, 0], [1, 0], [0, 1], [.5, 0], [0, .5], [.5, .5], [1/3, 1/3]])
        t = np.repeat(np.arange(len(c.T)), len(u))
        a, b = m.tangents(t, np.tile(u, (len(c.T), 1)))
        jac = np.einsum('ij,ij->i', np.cross(a, b), np.repeat(cr, len(u), 0))
        rows.append(('curved: Jacobian <= 0', int(np.sum(jac <= 0)), True))
        sag = np.linalg.norm(c.mid - (V[:, [1, 2, 0]] + V[:, [2, 0, 1]])/2, axis=2)/ell
        rows.append(('curved: max sagitta/chord', round(float(sag.max()), 3), False))
    return rows


def report(rows):
    return '\n'.join('%-30s %10s%s' % (name, v, '  FATAL' if fatal and v else '') for name, v, fatal in rows)


def fatal(rows):
    """Names of the failed fatal checks."""
    return [name for name, v, f in rows if f and v]


def solids(parts, spec):
    """Case of named triangle sets {name: (nt, 3, 3)} by spec (no stl key), in a temporary folder; raises on a
    failed fatal check."""
    d = tempfile.mkdtemp()
    write_stl(os.path.join(d, 'case.stl'), parts)
    c, rows = mesh(dict(spec, stl='case.stl'), d)
    if fatal(rows):
        raise ValueError('mesh checks: %s' % fatal(rows))
    return c


def demo(folder):
    """Spec of a coated PEC sphere (layered.py default) as STL solids 'coat', 'core' in folder, curved, snapped."""
    from geometry import icosphere
    P, T = icosphere(3)
    write_stl(os.path.join(folder, 'sphere.stl'), dict(coat=P[T], core=0.6*P[T]))
    return dict(stl='sphere.stl', k0=2.0, p=1, curved=True, n=10,
                regions=[dict(name='air', eps=1), dict(name='coat', eps=2.5)],
                faces=dict(coat=dict(type='PEN', plus='air', minus='coat', snap=dict(sphere=[0, 0, 0, 1.0])),
                           core=dict(type='PEC', plus='coat', minus=-1, ie='CFIE',
                                     snap=dict(sphere=[0, 0, 0, 0.6]))))


def main(argv=None):
    ap = argparse.ArgumentParser(description='Mesh the STL solids of a spec into a case; no spec: demo sphere.')
    ap.add_argument('spec', nargs='?', help='spec .json')
    ap.add_argument('--out', help='case path (no extension); default: next to the spec')
    a = ap.parse_args(argv)
    if a.spec:
        with open(a.spec) as f:
            spec = json.load(f)
        folder = os.path.dirname(os.path.abspath(a.spec))
        out = a.out or os.path.splitext(a.spec)[0]
    else:
        folder = tempfile.mkdtemp()
        spec, out = demo(folder), a.out or os.path.join(folder, 'demo')
    c, rows = mesh(spec, folder)
    c.write(out)
    print(c.summary())
    print(report(rows))
    print('case: %s.npz, %s.json' % (out, out))
    return c, rows


if __name__ == '__main__':
    c, rows = main()
    sys.exit(1 if fatal(rows) else 0)
