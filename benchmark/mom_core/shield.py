"""Closed shields: strict edge rule of GIBC faces for a Model (opt-in; the model itself also takes rims)."""
from collections import defaultdict

from faces import _mkey


def check_shields(m):
    """ValueError unless each edge of a GIBC triangle of Model m has exactly two triangles, both of the same
    GIBC (law and side regions): no open rim, no PEC, PMC, PEN or other GIBC beside it, no junction."""
    ids = []
    for S, faces, label in m.parts:
        key = [(F.type, F.plus, F.minus, _mkey(F)) for F in faces]
        ids += [key[0]]*S.nt if label is None else [key[i] for i in label]
    edges = defaultdict(list)
    for t, (a, b, c) in enumerate(m._vertices()[2].tolist()):
        for e in ((a, b), (b, c), (c, a)):
            edges[min(e), max(e)].append(ids[t])
    for e, f in edges.items():
        if any(k[0] == 'GIBC' for k in f):
            if len(f) != 2:
                raise ValueError('GIBC edge %s: %d triangles, 2 needed' % (e, len(f)))
            if f[0] != f[1]:
                raise ValueError('GIBC edge %s: beside another face' % (e,))
