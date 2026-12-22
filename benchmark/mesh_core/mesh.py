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
import smooth as sm                 # noqa: E402
import topology as tp               # noqa: E402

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


def mesh(spec, folder='.'):
    """Case and check rows of spec."""
    import gmsh
    s = dict(dict(p=1, curved=False, n=10, angle=40, ports=[], mid='hermite'), **spec)
    faces = {k: dict(FACE, **v) for k, v in s['faces'].items()}
    for F in faces.values():
        F['plus'], F['minus'] = _region(s, F['plus']), _region(s, F['minus'])
        F['ie'] = F['ie'] or mo.IES[F['type']][0]
    names = list(faces)
    k = [mo.medium(s['k0'], complex(R['eps']), complex(R.get('mu', 1)))[0] for R in s['regions']]
    h = {f: F.get('h') or min(2*math.pi/k[r].real/s['n'] for r in (F['plus'], F['minus']) if r >= 0)
         for f, F in faces.items()}
    angle = math.radians(s['angle'])
    gmsh.initialize(['', '-nopopup'])
    try:
        gmsh.option.setNumber('General.Terminal', 0)
        for f in [s['stl']] if isinstance(s['stl'], str) else s['stl']:
            gmsh.merge(os.path.join(folder, f))
        solid = _solids(gmsh, faces)
        X, T, label = _remesh(gmsh, solid, faces, h, angle)
    finally:
        gmsh.finalize()
    facets = [solid[nm] for nm in names]
    _orient(X, T, label, facets)
    used = np.unique(T[:, :3])
    new = np.zeros(len(X), np.int64)
    new[used] = np.arange(len(used))
    P, T = X[used], new[T[:, :3]]
    snaps = [F.get('snap') for F in faces.values()]
    for f, to in enumerate(snaps):                              # snap vertices
        v = np.unique(T[label == f])
        P[v] = sm.snap(P[v], to)
    mid = sm.curved(P, T, label, facets, snaps, s['mid'], angle) if s['curved'] else None
    regions = [dict(name=R['name'], eps=complex(R['eps']), mu=complex(R.get('mu', 1))) for R in s['regions']]
    fl = [dict({q: F[q] for q in FACE}, name=nm) for nm, F in faces.items()]
    ports = [_port(P, T, label, names, q) for q in s['ports']]
    c = ca.Case(P, T, label, s['k0'], s['p'], regions, fl, ports, mid)
    return c, check(c, s['n'])


def _solids(gmsh, faces):
    """STL solids of the merged files as facets (centroid tree, vertices) by name; one per face."""
    from scipy.spatial import cKDTree
    solid = {}
    for _, t in gmsh.model.getEntities(2):
        name = gmsh.model.getEntityName(2, t)
        if name not in faces:
            raise ValueError('solid %r has no face entry' % name)
        V = tp.triangles(gmsh, t)
        solid[name] = (cKDTree(V.mean(1)), V)
    if set(solid) != set(faces):
        raise ValueError('faces without a solid: %s' % sorted(set(faces) - set(solid)))
    return solid


def _remesh(gmsh, solid, faces, h, angle):
    """Nodes, triangles (corner nodes first) and face index of the gmsh mesh at size h, faces in order."""
    gmsh.model.mesh.removeDuplicateNodes()
    gmsh.model.mesh.createTopology()                            # keeps the solid boundaries
    gmsh.model.mesh.classifySurfaces(angle, True, True, math.pi)
    owner = {}
    for _, t in gmsh.model.getEntities(2):                      # patch -> solid by its old facets
        c = tp.triangles(gmsh, t).mean(1)
        d = {nm: solid[nm][0].query(c)[0].max() for nm in faces}
        owner[t] = min(d, key=d.get)
    real = tp.split(gmsh, owner, angle)
    gmsh.model.mesh.createGeometry()
    tp.grade(gmsh, real, owner, {f: F.get('edge') for f, F in faces.items()})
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
    index = np.zeros(int(tag.max()) + 1, np.int64)
    index[tag] = np.arange(len(tag))
    T, label = [], []
    for f, nm in enumerate(faces):
        for t in (t for t, o in owner.items() if o == nm):
            _, et, nodes = gmsh.model.mesh.getElements(2, t)
            if len(et):
                T.append(index[nodes[0]].reshape(-1, 3))
                label.append(np.full(len(T[-1]), f))
    return xyz.reshape(-1, 3), np.concatenate(T), np.concatenate(label)


def _orient(X, T, label, facets):
    """Turns each triangle to the side of the STL normal of the facet under its centroid (normal to plus)."""
    for f, (tree, V) in enumerate(facets):
        sel = np.flatnonzero(label == f)
        W = X[T[sel, :3]]
        _, j = sm.onto(W.mean(1), (tree, V), index=True)
        flip = sel[np.einsum('ij,ij->i', sm.cross(W), sm.cross(V)[j]) < 0]
        T[flip, 1:3] = T[flip, 2:0:-1]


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
    cr = sm.cross(V)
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
        rows.append(('curved: Jacobian <= 0', int(np.sum(sm.jacobians(c.P, c.T, c.mid) <= 0)), True))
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
