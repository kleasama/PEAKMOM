"""gmsh model of the STL solids before meshing: corners kept on patch boundaries, size graded to face edges."""
import math

import numpy as np


def _nodes(gmsh):
    """Mesh nodes indexed by their gmsh tag."""
    tag, xyz, _ = gmsh.model.mesh.getNodes()
    X = np.zeros((int(tag.max()) + 1, 3))
    X[tag] = xyz.reshape(-1, 3)
    return X


def triangles(gmsh, t):
    """Vertices (nt, 3, 3) of the triangles of surface t (corner nodes of each element)."""
    _, et, nodes = gmsh.model.mesh.getElements(2, t)
    return _nodes(gmsh)[nodes[0]].reshape(len(et[0]), -1, 3)[:, :3]


def split(gmsh, owner, angle):
    """Points at the corners of the patch boundaries: nodes where a curve turns by more than angle, except on the
    seams that classifySurfaces puts on smooth surfaces.  owner: patch -> solid.  No corner: model unchanged.
    Returns the curves that are not seams."""
    model = gmsh.model
    X = _nodes(gmsh)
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


def grade(gmsh, curves, owner, edge):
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
