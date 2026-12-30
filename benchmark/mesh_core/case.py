"""Case files: one meshed model for mom_core.  path.npz holds the arrays, path.json the labels and properties.

    npz: P (np, 3) nodes; T (nt, 3); label (nt,) face index; mid (nt, 3, 3) if curved (edge l opposite
         vertex l); port<i> (nv,) vertex indices of port i; port<i>_ab (2, 3) its ends a, b
    json: k0, p, curved; regions [{name, eps, mu}] (region 0: outside); faces [{name, type, plus, minus, ie,
          alpha, law}]; ports [{name, nu, V, ng, faces, load}]; complex as a string '(re+imj)'
    model(): ports on an interface give a model.Gap, on a sheet (faces given) a model.Feed;
    loads(): series Z_L (ohm) per port

    c = Case.from_model(m, gaps); c.write('pifa'); c = read('pifa'); m, gaps = c.model()

Faces with the same region pair and a 'PEN' face form one interface (Model.add with labels); faces with equal
properties form one part.  from_model: parts share the nodes at common points, so equal parts stay joined.
An edge of two parts is a junction: Model joins it by junction functions (no line charge).
"""
import argparse
import json
import os
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, os.pardir, 'mom_core'))
import engine as en
import model as mo


def _out(v):
    """JSON value of a number, complex or nested list."""
    if isinstance(v, (list, tuple, np.ndarray)):
        return [_out(u) for u in v]
    v = complex(v)
    return v.real if v.imag == 0 else repr(v)


def _in(v):
    return [_in(u) for u in v] if isinstance(v, list) else complex(v)


def law_out(z):
    """JSON of a face law: None, number, 2 x 2 or Stack."""
    if isinstance(z, mo.Stack):
        return dict(layers=_out(z.layers), back=z.back if z.back in (None, 'PEC') else _out(z.back), deembed=z.deembed)
    return None if z is None else _out(z)


IFACE = tuple(mo.IES)                             # face types that join an interface (same region pair)


def _real(v):
    """Complex v, as a float if real."""
    v = complex(v)
    return v.real if v.imag == 0 else v


def law_in(z):
    """Face law of its JSON (law_out)."""
    if isinstance(z, dict):
        back = z['back'] if z['back'] in (None, 'PEC') else [c.real for c in _in(z['back'])]
        return mo.Stack([[c if i < 2 else c.real for i, c in enumerate(_in(L))] for L in z['layers']], back,
                        z.get('deembed'))
    return None if z is None else _in(z)


class Case:
    """Meshed model: points P (np, 3), triangles T (nt, 3), label (nt,) = index into faces, mid (nt, 3, 3) or None
    (flat), and the k0, p, regions, faces, ports of the case file (header of this module)."""
    def __init__(self, P, T, label, k0, p, regions, faces, ports=(), mid=None):
        self.P, self.T, self.label = np.asarray(P, np.float64), np.asarray(T, np.int64), np.asarray(label, np.int64)
        self.mid, self.k0, self.p = None if mid is None else np.asarray(mid, np.float64), k0, p
        self.regions, self.faces, self.ports = list(regions), list(faces), list(ports)

    @classmethod
    def from_model(cls, m, gaps=(), names=None):
        """Case of a Model m (before or after fill) and its gaps."""
        T, label, mid, faces, off = [], [], [], [], 0
        for S, fl, lab in m.parts:
            T.append(S.T + off)
            label.append(len(faces) + (np.zeros(S.nt, int) if lab is None else lab))
            if S.curved:
                mid.append(S.mesh.nodes[:, 3:])
            faces += [dict(type=F.type, plus=F.plus, minus=F.minus, ie=F.ie, alpha=F.alpha, law=law_out(F.law))
                      for F in fl]
            off += len(S.P)
        for i, F in enumerate(faces):
            F['name'] = names[i] if names else 'face%d' % i
        P, gid, _ = m._vertices()
        part = np.repeat(np.arange(len(m.parts)), [len(S.P) for S, _, _ in m.parts])
        first = np.unique(gid, return_index=True)[1][gid]      # nodes of two parts at one place become one node;
        shared = np.isin(gid, gid[part != part[first]])        # a slit inside one part stays open
        keep, gid = np.unique(np.where(shared, first, np.arange(len(P))), return_inverse=True)
        ports = []
        for i, g in enumerate(gaps):
            on, off = [], 0
            for S, _, _ in m.parts:
                if g.on is None:
                    t = g.b - g.a
                    ln = np.linalg.norm(t)
                    d = S.P - g.a
                    s = d @ t/ln
                    hit = (np.linalg.norm(d - np.outer(s, t/ln), axis=1) < 1e-9*ln) & (s > -1e-9*ln)\
                        & (s < ln*(1 + 1e-9))
                else:
                    hit = np.asarray(g.on(S.P), bool)
                on.append(off + np.flatnonzero(hit))
                off += len(S.P)
            ports.append(dict(name='port%d' % i, nu=list(map(float, g.nu)), V=_out(g.V), ng=g.ng,
                              verts=np.unique(gid[np.concatenate(on)]), ab=np.stack([g.a, g.b])))
        regions = [dict(name='region%d' % r, eps=e, mu=u) for r, (e, u) in enumerate(m.media)]
        return cls(P[keep], gid[np.concatenate(T)], np.concatenate(label), m.k0, m.parts[0][0].p,
                   regions, faces, ports, np.concatenate(mid) if mid else None)

    def write(self, path):
        arr = dict(P=self.P, T=self.T, label=self.label)
        if self.mid is not None:
            arr['mid'] = self.mid
        for i, q in enumerate(self.ports):
            arr['port%d' % i], arr['port%d_ab' % i] = q['verts'], q['ab']
        np.savez(path + '.npz', **arr)
        spec = dict(k0=self.k0, p=self.p, curved=self.mid is not None,
                    regions=[dict(R, eps=_out(R['eps']), mu=_out(R['mu'])) for R in self.regions],
                    faces=self.faces,
                    ports=[{k: v for k, v in q.items() if k not in ('verts', 'ab')} for q in self.ports])
        with open(path + '.json', 'w') as f:
            json.dump(spec, f, indent=1)

    def parts(self):
        """Face lists of the Model parts, in the order of their first face: an interface (region pair with a 'PEN'
        face and its PEC, PMC, GIBC faces) or faces with equal properties (one face of the model)."""
        key = [json.dumps([F[q] for q in ('type', 'plus', 'minus', 'ie', 'alpha', 'law')]) for F in self.faces]
        out, seen = [], set()
        for f, F in enumerate(self.faces):
            if f in seen:
                continue
            group = [g for g in range(len(self.faces)) if key[g] == key[f]]
            if F['type'] in IFACE:
                pair = [g for g, G in enumerate(self.faces) if G['type'] in IFACE
                        and (G['plus'], G['minus']) == (F['plus'], F['minus'])]
                if any(self.faces[g]['type'] == 'PEN' for g in pair):
                    group = pair
            seen.update(group)
            out.append(group)
        return out

    def junctions(self):
        """Edges (u, v) of triangles in two or more parts."""
        part = np.zeros(len(self.faces), int)
        for i, group in enumerate(self.parts()):
            part[group] = i
        e = np.sort(self.T[:, [[1, 2], [2, 0], [0, 1]]], axis=2).reshape(-1, 2)
        ep = np.unique(np.column_stack([e, np.repeat(part[self.label], 3)]), axis=0)
        u, n = np.unique(ep[:, :2], axis=0, return_counts=True)
        return u[n > 1]

    def model(self):
        """Model and gaps of the case."""
        m = mo.Model(self.k0, [(R['eps'], R['mu']) for R in self.regions])
        parts = self.parts()
        for group in parts:
            sel = np.isin(self.label, group)
            T = self.T[sel]
            if self.mid is None:
                S = en.flat(self.P, T, self.p)
            else:
                S = en.curved(self.P, T, self.p, mid=self.mid[sel])
            faces = [mo.Face(F['type'], F['plus'], F['minus'], F['ie'], F['alpha'], law_in(F['law']))
                     for F in (self.faces[g] for g in group)]
            if not any(F.type == 'PEN' for F in faces):
                m.add(S, faces[0])
            else:
                m.add(S, faces, np.searchsorted(group, self.label[sel]))
        tlab = np.concatenate([self.label[np.isin(self.label, g)] for g in parts])
        return m, [self._port(parts, tlab, q) for q in self.ports]

    def _port(self, parts, tlab, q):
        """Gap of port q on an interface; on a sheet (faces a, b) a Feed: unknowns across the cut that pair a
        triangle of face a with one of face b."""
        on = np.zeros(len(self.P), bool)
        on[q['verts']] = True
        group = next((g for g in parts if 'faces' in q and q['faces'][0] in g), [])
        if group and not any(self.faces[f]['type'] == 'PEN' for f in group):
            a, b = q['faces']
            return mo.Feed(on, tlab == a, tlab == b, _real(q['V']))
        return mo.Gap(q['ab'][0], q['ab'][1], q['nu'], _real(q['V']), q['ng'], on=lambda Q: on)

    def loads(self):
        """Series load (ohm) of each port, None if none: for Model.network."""
        return [None if q.get('load') is None else complex(q['load']) for q in self.ports]

    def csv(self, folder):
        """Arrays as text: P, T, label, mid (nt x 9), port<i> (all digits)."""
        os.makedirs(folder, exist_ok=True)
        arr = dict(P=self.P, T=self.T, label=self.label)
        if self.mid is not None:
            arr['mid'] = self.mid.reshape(-1, 9)
        for i, q in enumerate(self.ports):
            arr['port%d' % i] = q['verts']
        for k, v in arr.items():
            np.savetxt(os.path.join(folder, k + '.csv'), v, '%d' if v.dtype.kind == 'i' else '%.17g', ',')

    def summary(self):
        lines = ['%d nodes, %d triangles, p %d, %s, k0 %g' % (len(self.P), len(self.T), self.p,
                                                              'curved' if self.mid is not None else 'flat', self.k0),
                 'region  name  eps  mu']
        lines += ['%d  %s  %s  %s' % (r, R['name'], R['eps'], R['mu']) for r, R in enumerate(self.regions)]
        lines.append('face  name  type  plus  minus  ie  triangles')
        lines += ['%d  %s  %s  %d  %d  %s  %d' % (f, F['name'], F['type'], F['plus'], F['minus'], F['ie'],
                                                 np.sum(self.label == f)) for f, F in enumerate(self.faces)]
        lines += ['port %s: %d vertices' % (q['name'], len(q['verts'])) for q in self.ports]
        lines.append('junction edges between parts: %d' % len(self.junctions()))
        return '\n'.join(lines)


def read(path):
    """Case of path.npz and path.json."""
    with open(path + '.json') as f:
        s = json.load(f)
    a = np.load(path + '.npz')
    ports = [dict(q, verts=a['port%d' % i], ab=a['port%d_ab' % i]) for i, q in enumerate(s['ports'])]
    regions = [dict(R, eps=complex(R['eps']), mu=complex(R['mu'])) for R in s['regions']]
    return Case(a['P'], a['T'], a['label'], s['k0'], s['p'], regions, s['faces'], ports,
                a['mid'] if s['curved'] else None)


def demo(path):
    """Case of a coated PEC sphere (icosphere level 1, curved, p 1), written to path."""
    from geometry import icosphere
    P, T = icosphere(1)
    m = mo.Model(2.0, [(1, 1), ('(4+0.1j)', 1)])
    for i, r in enumerate((1.0, 0.8)):
        m.add(en.curved(r*P, T, 1, lambda q, r=r: r*q/np.linalg.norm(q, axis=1)[:, None]),
              mo.Face('PEN', 0, 1) if i == 0 else mo.Face('PEC', 1, -1))
    Case.from_model(m, names=['coat', 'core']).write(path)


def main(argv=None):
    ap = argparse.ArgumentParser(description='Summary of a case (path without .npz/.json); no path: a demo case.')
    ap.add_argument('path', nargs='?')
    ap.add_argument('--csv', metavar='DIR', help='write the arrays as text files to DIR')
    a = ap.parse_args(argv)
    path = a.path
    if path is None:
        path = os.path.join(tempfile.mkdtemp(), 'demo')
        demo(path)
    c = read(path)
    print(c.summary())
    if a.csv:
        c.csv(a.csv)
    return c


if __name__ == '__main__':
    main()
