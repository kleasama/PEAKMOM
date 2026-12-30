"""Junction edges: triangles of different sets meet; +-1 functions without line charge, their rows."""
from types import SimpleNamespace

import numpy as np

import engine as en
from faces import Face, _mkey, _Set
from sheets import _closed, _sheetform


def _nullspace(rows, n):
    """+-1 basis of the null space of the integer matrix rows (m, n), by exact rational elimination."""
    from fractions import Fraction
    A = [[Fraction(v) for v in r] for r in rows if any(r)]
    piv, i = [], 0
    for j in range(n):
        k = next((k for k in range(i, len(A)) if A[k][j] != 0), None)
        if k is None:
            continue
        A[i], A[k] = A[k], A[i]
        A[i] = [v/A[i][j] for v in A[i]]
        for k in range(len(A)):
            if k != i and A[k][j] != 0:
                A[k] = [x - A[k][j]*y for x, y in zip(A[k], A[i])]
        piv.append(j)
        i += 1
    out = []
    for f in (j for j in range(n) if j not in piv):
        v = [Fraction(0)]*n
        v[f] = Fraction(1)
        for r, j in enumerate(piv):
            v[j] = -A[r][f]
        assert all(x.denominator == 1 and abs(x) <= 1 for x in v), 'junction basis not +-1'
        out.append([int(x) for x in v])
    return out


def _merge(P, tol):
    """Vertex ids (n,): points within tol share one id."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    from scipy.spatial import cKDTree
    ij = cKDTree(P).query_pairs(tol, output_type='ndarray')
    return connected_components(coo_matrix((np.ones(len(ij)), ij.T), (len(P), len(P))), directed=False)[1]


class Junctions:
    """Junction part of Model.  Needs: parts, sets, t0, v0 (core.py).  Gives: _joined (surfaces of the builders),
    _junctions (junction functions, their number), _vertices."""

    def _vertices(self):
        """Points of all parts, their ids (merged within 1e-9 of the model size) and the corner ids (nt, 3)."""
        P = np.concatenate([S.P for S, _, _ in self.parts])
        gid = _merge(P, 1e-9*(np.ptp(P, 0).max() or 1.0)) if len(self.parts) > 1 else np.arange(len(P))
        v0 = np.cumsum([0] + [len(S.P) for S, _, _ in self.parts])
        return P, gid, np.concatenate([gid[v0[f] + S.T] for f, (S, _, _) in enumerate(self.parts)])

    def _joined(self):
        """Surfaces of the set builders: (S, faces, label, gt, v0), gt: triangles of S in the model, v0: first
        point.  Parts of one GIBC face (one law, ie, side regions; no labels) that meet at an edge of two triangles
        are one surface: a cut is no rim, and the union shows if a Stack is closed.  Model.parts stays as it is."""
        out = [(S, F, lab, np.arange(t, t + S.nt), v) for (S, F, lab), t, v in zip(self.parts, self.t0, self.v0)]
        gibc = {f: F[0] for f, (_, F, lab) in enumerate(self.parts) if lab is None and F[0].type == 'GIBC'}
        if len(gibc) < 2:
            return out
        P, gid, tv = self._vertices()
        part, key = np.repeat(np.arange(len(out)), np.diff(self.t0)), {
            f: (_mkey(F), F.ie, F.alpha if F.ie == 'CFIE' else 0) for f, F in gibc.items()}
        e = tv[:, [[1, 2], [2, 0], [0, 1]]].reshape(-1, 2)
        ids, cnt = np.unique(np.sort(e, 1), axis=0, return_inverse=True, return_counts=True)[1:]
        i, j = np.argsort(ids.ravel(), kind='stable')[(np.cumsum(cnt) - cnt)[cnt == 2][:, None] + [0, 1]].T
        pairs = np.unique(np.stack([part[i//3], part[j//3], e[i, 0] == e[j, 1]], 1), axis=0)     # same normal side?
        group, turned = np.arange(len(out)), []
        for f, g, side in pairs:
            if f == g or f not in gibc or g not in gibc:
                continue
            F, G = gibc[f], gibc[g]
            if side and key[f] == key[g] and (F.plus, F.minus) == (G.plus, G.minus):
                group[group == group[g]] = group[f]
            elif F.place != 'sheet' and (F.plus, F.minus) == (G.minus, G.plus):
                turned.append((f, g))
        for f, g in turned:                                    # opposite normals
            film = all(F.lawkind == 'twoport' and _sheetform(self._chain(F)) for F in (gibc[f], gibc[g]))
            both = np.isin(group[part], group[[f, g]])
            if film or key[f] == key[g] and getattr(gibc[f].law, 'layers', None) and _closed(tv[both]):
                raise ValueError('a GIBC film in parts needs one normal side')
        for q in np.unique(group):
            fs = np.flatnonzero(group == q)
            if len(fs) > 1:
                S = self._union(fs, P, gid)
                out[fs[0]] = S, self.parts[fs[0]][1], None, np.concatenate([out[f][3] for f in fs]), 0
                for f in fs[1:]:
                    out[f] = None
        return [o for o in out if o]

    def _union(self, fs, P, gid):
        """Surface of the parts fs on the points P of all parts: points with one id gid in two parts are one; a slit in
        one part stays open."""
        used = [np.unique(self.v0[f] + self.parts[f][0].T) for f in fs]
        pts, own = np.concatenate(used), np.repeat(fs, [len(u) for u in used])
        _, first, inv = np.unique(gid[pts], return_index=True, return_inverse=True)
        shared = np.isin(inv, inv[own != own[first][inv]])      # points of two parts
        vid = np.arange(len(P))
        vid[pts] = np.where(shared, pts[first][inv], pts)
        S0, T = self.parts[fs[0]][0], np.concatenate([vid[self.v0[f] + self.parts[f][0].T] for f in fs])
        S = SimpleNamespace(P=P, T=T, p=S0.p, curved=S0.curved, nt=len(T))
        S.dof, S.N, S.extra, S.edge, S.flux = en.unknowns(T, P, S.p, S.curved)
        return S

    def _junctions(self):
        """Edges whose triangles differ in their sets (parts; rims of metal in an interface; vertices merged
        within 1e-9 of the model size): the edge unknowns of the sets there give way to junction functions, a
        +-1 basis (per Gauss point q) of the half fluxes that leave no line charge in any region: the sum of
        sigma s over the J (M) halves that face region r is 0; film sheet halves are 0.  Dielectric edge: one
        J, one M; metal only: m - 1.  Rows of a function: _jrows; PS faces: _psmix.  Refused: a set with a
        projected m (MFIE, CFIE GIBC, PS film: the projection has no junction part) and an open sheet (GSTC
        rows).  Sets get jdof (row, slot, n, sign).  Returns the number of functions."""
        halves = self._junction_edges()
        if not halves:
            return 0
        self._psmix(halves)
        nj = self._junction_functions(halves)
        for st in self.sets:
            use = (st.dof != 0).any(1)
            use[[r for r, _, _, _ in st.jdof]] = True
            idx = np.cumsum(use) - 1
            st.tri, st.dof = st.tri[use], st.dof[use]
            st.jdof = [(int(idx[r]), a, n, sg) for r, a, n, sg in st.jdof]
        return nj

    def _junction_edges(self):
        """{junction edge: its halves (set, triangle, edge l, forward)}; the sets drop their edge unknowns there."""
        tv = self._vertices()[2]
        member = np.zeros((len(tv), len(self.sets)), bool)      # sets of each triangle
        for c, st in enumerate(self.sets):
            member[st.own, c] = True
        tkey = np.unique(member, axis=0, return_inverse=True)[1].ravel()
        e = np.sort(tv[:, [[1, 2], [2, 0], [0, 1]]], axis=2).reshape(-1, 2)
        u, n = np.unique(np.unique(np.column_stack([e, np.repeat(tkey, 3)]), axis=0)[:, :2], axis=0,
                         return_counts=True)
        junc = {tuple(k) for k in u[n > 1]}
        if not junc:
            return {}
        key = lambda t, l: tuple(sorted((tv[t, (l + 1) % 3], tv[t, (l + 2) % 3])))
        halves = {k: [] for k in junc}                         # (set, triangle, edge l, global u < v)
        for c, st in enumerate(self.sets):
            hit = [(t, l) for t in st.own for l in range(3) if key(t, l) in junc]
            if not hit:
                continue
            if st.proj or not (st.zsh is None or st.ms):
                raise ValueError('%s at a junction edge' % ('GIBC ' + st.face.ie if st.proj else 'open GIBC sheet'))
            keep = np.ones(st.N + 1, bool)                    # drop the edge unknowns at junction edges
            for i, (_, _, tp, tm) in enumerate(st.edge):
                ka = set(tv[tp]) & set(tv[tm])
                keep[i + 1] = not (len(ka) == 2 and tuple(sorted(ka)) in junc)
            new = np.where(keep, np.cumsum(keep) - 1, 0)
            st.dof = (np.sign(st.dof)*new[np.abs(st.dof)]).astype(np.int32)
            ke = keep[1:len(st.edge) + 1]
            st.edge, st.flux, st.N = st.edge[ke], st.flux[ke], int(keep[1:].sum())
            for t, l in hit:
                halves[key(t, l)].append((c, t, l, tv[t, (l + 1) % 3] < tv[t, (l + 2) % 3]))
        return halves

    def _junction_functions(self, halves):
        """Junction functions of each edge on the slots of its sets (_jslot); their number."""
        p, nj = self.p, 0
        for hs in halves.values():
            # {region: sigma} of each half
            sigma_of = [{r: s for r, s, _ in self.sets[c].sides if s} for c, _, _, _ in hs]
            regions = sorted({r for sd in sigma_of for r in sd})
            rows = [[sd.get(r, 0)*(self.sets[c].kind == kd) for (c, _, _, _), sd in zip(hs, sigma_of)]
                    for kd in 'JM' for r in regions]
            rows += [[int(i == k) for i in range(len(hs))] for k, (c, _, _, _) in enumerate(hs)
                     if self.sets[c].ms and not self._filmcut(hs)]     # film J_s, M_s: free sheet edge at a rim
            vecs = _nullspace(rows, len(hs))
            for vec, sets in zip(vecs, self._jrows([c for c, _, _, _ in hs], sigma_of, vecs)):
                for q in range(p):
                    for (_, t, l, fwd), c, sg in zip(hs, sets, vec):
                        if sg:
                            self._jslot(self.sets[c], t, l*p + (q if fwd else p - 1 - q), nj, sg)
                    nj += 1
        return nj

    def _filmcut(self, hs):
        """True if the halves hs are a cut in one film (parts with labels): two triangles, one law and normal side."""
        film = {(t, fwd, self.sets[c].face.plus, self.sets[c].zsh.tobytes()) for c, t, _, fwd in hs if self.sets[c].ms}
        return len({t for _, t, _, _ in hs}) == 2 == len(film) == len({f[1] for f in film}) and \
            len({f[2:] for f in film}) == 1

    def _psmix(self, halves):
        """PS and CPS sets with both rows (st.mix), Eq. (psmix).  One-region rows need a full test space on
        the boundary of each region.  They stay at a plain edge: all halves are of one PS face (same plus
        and minus regions, ie, alpha; one face in parts).  At each other junction edge (metal rim, three or
        more regions, opposite normals, PS beside CPS, any other face) the PS sets, and the sets that plain
        edges join to them, take the E and the H row of both regions at 1/2: half the PMCHWT rows (CPS: no
        n x H term)."""
        par, hit = {}, set()

        def find(i):
            while par.setdefault(i, i) != i:
                par[i] = i = par[par[i]]
            return i

        for hs in halves.values():
            ps = [c for c, _, _, _ in hs if self.sets[c].face.ie in ('PS', 'CPS')]
            for c in ps:
                par[find(c)] = find(ps[0])
            F = {(f.plus, f.minus, f.ie, f.alpha if f.ie == 'CPS' else 0) for f in (self.sets[c].face for c in ps)}
            if len(F) > 1 or ps and len(ps) < len(hs):
                hit.update(ps)
        hit = {find(c) for c in hit}
        for c in list(par):
            if find(c) in hit:
                self.sets[c].mix = (self.sets[c].face.plus, self.sets[c].face.minus)

    def _jrows(self, cs, sides, vecs):
        """Row sets of the junction functions vecs of one edge (halves: sets cs, sides {region: sigma}): one
        list of sets per function.  Rule (Eq. jrow): a function restricted to one region has no line
        charge, so one row weight per region gives no line term.
        1. In each region the halves of the function have equal rows (_tag): each half keeps its set.
        2. Else the function takes the field row alone, E (J) or H (M), in each of its regions (PMCHWT row;
           metal: EFIE row).  A half with other rows moves to a seam set (_seam).  PS halves here are mixed
           (_psmix), so no region lacks a row.
        A function with an impedance M half keeps its sets: its row is the Gram row alone (_bcrows)."""
        out = []
        for vec in vecs:
            hv = [(self.sets[c], sd) for c, sd, sg in zip(cs, sides, vec) if sg]
            tags = {}
            for st, sd in hv:
                for r in sd:
                    tags.setdefault(r, set()).add(self._tag(st, r))
            if all(len(tg) == 1 for tg in tags.values()) or any(st.rows != 'field' for st, _ in hv):
                out.append(cs)
                continue
            out.append([self._seam(c, {r: 1.0 for r in sd})
                        if sg and any(self._tag(self.sets[c], r) != 1.0 for r in sd) else c
                        for c, sd, sg in zip(cs, sides, vec)])
        return out

    def _tag(self, st, r):
        """Row of set st in region r as a tag: the weight (float) of its E (J) or H (M) field row; with an
        n x part (CPS, MFIE, CFIE): (type, kind, alpha).  Equal tags are equal rows."""
        F = st.face
        if F.ie in ('PS', 'CPS'):
            w = self._roww(st, r)
            return (F.type, 'CPS', F.alpha) if w and self._cps(st, r) else float(w)
        if F.ie in ('MFIE', 'CFIE'):
            return F.type, 'CFIE', 0.0 if F.ie == 'MFIE' else F.alpha
        return 1.0

    def _seam(self, c, w):
        """Seam set of set c with the field rows w {region: weight} (made once per w): the currents of c, no
        unknowns of its own.  It holds the junction halves of c whose rows differ from the rows of the
        function (_jrows): a half tested by its own row leaves a line term.  Rows: E (J) or H (M) alone,
        extinction trace (PEN: the PS sign)."""
        st = self.sets[c]
        F = st.face
        key = tuple(sorted(w.items()))
        if key not in st.seam:
            face = Face(F.type, F.plus, F.minus, 'PS' if F.type == 'PEN' else 'EFIE')
            new = _Set(st.kind, face, st.sides, np.zeros(0, st.tri.dtype),
                       np.zeros((0, st.dof.shape[1]), np.int32), 0, st.edge[:0], st.flux[:0], np.zeros(0, int))
            new.base, new.roww = c, dict(w)
            st.seam[key] = len(self.sets)
            self.sets.append(new)
        return st.seam[key]

    @staticmethod
    def _jslot(st, t, a, n, sg):
        """Junction unknown n (sign sg) on slot a of triangle t of set st: a free row of t, else a new row."""
        for r in np.flatnonzero(st.tri == t):
            if st.dof[r, a] == 0 and (r, a) not in st.jtaken:
                break
        else:
            st.tri = np.append(st.tri, t)
            st.dof = np.vstack([st.dof, np.zeros((1, st.dof.shape[1]), np.int32)])
            r = len(st.tri) - 1
        st.jdof.append((int(r), a, n, sg))
        st.jtaken.add((int(r), a))
