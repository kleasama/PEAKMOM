"""STL to case: gmsh remeshes each named STL solid (one solid = one face) at h = lambda/n of its regions; flat or
curved (order 2) triangles; ports on the line where two faces meet; checks.  Needs gmsh and SciPy.

    c, rows = mesh(spec, folder); c.write(path)        spec: dict as SPEC below; folder: STL paths base

spec: stl (file or list); k0, p, curved, n (elements per wavelength), angle (feature angle, deg);
regions [{name, eps, mu}] (region 0: outside); faces {solid: {kind, plus, minus, form, alpha, z, snap}}
(plus, minus: region index or name; plus is the side of the STL normal; snap {"sphere": [cx, cy, cz, r]} or
{"cylinder": [cx, cy, cz, ax, ay, az, r]} puts the nodes on it; h: element size of the face, default lambda/n); ports [{name, faces: [a, b], nu, V, load}]: on an
interface a Gap, on a sheet a Feed (current from face a to face b).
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

FACE = dict(kind='D', plus=0, minus=-1, form='EFIE', alpha=0.5, z=None)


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
    s = dict(dict(p=1, curved=False, n=10, angle=40, ports=[]), **spec)
    faces = {k: dict(FACE, **v) for k, v in s['faces'].items()}
    for F in faces.values():
        F['plus'], F['minus'] = _region(s, F['plus']), _region(s, F['minus'])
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
            assert name in faces, 'solid %r has no face entry' % name
            V = _triangles(gmsh, t, 3)
            src[name] = (cKDTree(V.mean(1)), np.cross(V[:, 1] - V[:, 0], V[:, 2] - V[:, 0]), t)
            stl[name] = (src[name][0], V)
        assert set(src) == set(faces), 'faces without a solid: %s' % sorted(set(faces) - set(src))
        gmsh.model.mesh.removeDuplicateNodes()
        gmsh.model.mesh.createTopology()                       # keeps the solid boundaries
        gmsh.model.mesh.classifySurfaces(math.radians(s['angle']), True, True, math.pi)
        gmsh.model.mesh.createGeometry()
        owner = {}
        for _, t in gmsh.model.getEntities(2):                 # patch -> solid by its old facets
            c = _triangles(gmsh, t, 3).mean(1)
            d = {nm: src[nm][0].query(c)[0].max() for nm in names}
            owner[t] = min(d, key=d.get)
        hs = {(2, t): h[f] for t, f in owner.items()}
        for dim in (1, 0):
            for _, t in gmsh.model.getEntities(dim):
                up = gmsh.model.getAdjacencies(dim, t)[0]
                hs[(dim, t)] = min(hs[(dim + 1, u)] for u in up) if len(up) else min(h.values())
        gmsh.model.mesh.setSizeCallback(lambda dim, tag, x, y, z, lc: hs.get((dim, tag), lc))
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
    mid = None
    if s['curved']:                                             # chord midpoint on the sphere or on the STL
        V = P[T3]
        mid = (V[:, [1, 2, 0]] + V[:, [2, 0, 1]])/2
        for f, nm in enumerate(names):
            sel = label == f
            snap = faces[nm].get('snap')
            mid[sel] = _snap(mid[sel], snap) if snap else _onto(mid[sel].reshape(-1, 3), stl[nm]).reshape(-1, 3, 3)
        mid = _shared(T3, label, mid, (V[:, [1, 2, 0]] + V[:, [2, 0, 1]])/2,
                      np.array([bool(faces[nm].get('snap')) for nm in names]))
    T = T3
    regions = [dict(name=R['name'], eps=complex(R['eps']), mu=complex(R.get('mu', 1))) for R in s['regions']]
    fl = [dict({q: F[q] for q in FACE}, name=nm) for nm, F in faces.items()]
    ports = [_port(P, T, label, names, q) for q in s['ports']]
    c = ca.Case(P, T, label, s['k0'], s['p'], regions, fl, ports, mid)
    return c, check(c, s['n'])


def _triangles(gmsh, t, n):
    """Vertices (nt, 3, 3) of the triangles of surface t (first n nodes of each element)."""
    _, et, nodes = gmsh.model.mesh.getElements(2, t)
    tag, xyz, _ = gmsh.model.mesh.getNodes()
    X = np.zeros((int(tag.max()) + 1, 3))
    X[tag] = xyz.reshape(-1, 3)
    return X[nodes[0]].reshape(len(et[0]), -1, 3)[:, :n]


def _onto(x, facets, k=8, index=False):
    """Closest points to x (m, 3) on the triangles facets (tree of centroids, (nf, 3, 3)) among the k nearest
    centroids; index: also the facet of each point."""
    tree, V = facets
    k = min(k, len(V))
    idx = tree.query(x, k)[1].reshape(len(x), k)
    a, b, c = (V[idx, i] for i in range(3))                     # (m, k, 3)
    e0, e1, d = b - a, c - a, x[:, None] - a
    G = np.stack([np.stack([np.einsum('mki,mki->mk', u, v) for v in (e0, e1)], -1) for u in (e0, e1)], -2)
    r = np.stack([np.einsum('mki,mki->mk', d, u) for u in (e0, e1)], -1)
    st = np.linalg.solve(G, r[..., None])[..., 0]
    cand = [a + st[..., :1]*e0 + st[..., 1:]*e1]
    inside = (st >= 0).all(-1) & (st.sum(-1) <= 1)
    for p, q in ((a, b), (b, c), (c, a)):                       # edges
        t = np.clip(np.einsum('mki,mki->mk', x[:, None] - p, q - p)/np.einsum('mki,mki->mk', q - p, q - p), 0, 1)
        cand.append(p + t[..., None]*(q - p))
    dist = np.stack([np.linalg.norm(x[:, None] - y, axis=-1) for y in cand], -1)
    dist[..., 0] = np.where(inside, dist[..., 0], np.inf)
    j = dist.reshape(len(x), -1).argmin(1)
    y = np.stack(cand, 2).reshape(len(x), -1, 3)[np.arange(len(x)), j]
    return (y, idx[np.arange(len(x)), j//len(cand)]) if index else y


def _shared(T, label, mid, chord, snapped):
    """One mid node per edge (watertight): of a snapped face if any, else of the one face, else the chord
    midpoint (an edge between unsnapped faces stays straight)."""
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
    np.logical_or.at(mixed, inv, lab != lab[pick[inv]])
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
    assert len(cut), 'port %s: faces do not meet' % q['name']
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


def demo(folder):
    """Spec of a coated PEC sphere (layered.py default) as STL solids 'coat', 'core' in folder, curved, snapped."""
    from geometry import icosphere
    P, T = icosphere(3)
    write_stl(os.path.join(folder, 'sphere.stl'), dict(coat=P[T], core=0.6*P[T]))
    return dict(stl='sphere.stl', k0=2.0, p=1, curved=True, n=10,
                regions=[dict(name='air', eps=1), dict(name='coat', eps=2.5)],
                faces=dict(coat=dict(kind='D', plus='air', minus='coat', snap=dict(sphere=[0, 0, 0, 1.0])),
                           core=dict(kind='PEC', plus='coat', minus=-1, form='CFIE',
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
    sys.exit(1 if any(f and v for _, v, f in rows) else 0)
