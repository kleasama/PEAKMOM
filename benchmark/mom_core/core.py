"""Model: parts, current sets, coefficient tables, fill, Gram matrices, currents, fields."""
import numpy as np

import engine as en
from basis import RT as RefRT
from engine import IK, INK, K, L, NK, NL
from faces import Face, Forms, _groups
from geometry import CORNERS, _curved_frame, monomials
from junctions import Junctions
from media import ETA0, medium
from ports import Ports
from rt import RT, physical
from sheets import Sheets
from sources import Excitations

NEAR = 1.0            # graded rule (_graded): parts of a triangle nearer to a source point than NEAR of their size


class Model(Forms, Sheets, Junctions, Excitations, Ports):
    """Region model; usage, face types and sources: model.py.  Parts: Forms (faces.py) set builders; Sheets (sheets.py)
    impedance rows, projection, normal polarisation; Junctions (junctions.py) junction functions; Excitations
    (sources.py) rhs; Ports (ports.py) port, network, current.  Here: build, fill, Gram matrices, region, fields.

    set by            attributes
    __init__, add     k0, media, k, eta; parts [(surface, faces, label or None)]
    _surface          S (identity surface of all triangles), curved, p, nbf; t0, v0: first triangle, point of each part
    build             sets [_Set]; caches _gt, _gok, _gm (Gram), _bd, _faced (region boundary)
    _number           N; nset: unknowns before the junction functions
    _region_slots     slots [(tri, set, signed unknowns)] per region
    _coefficients     coef, cproj (stripes), wrhs (right-hand side)
    fill              sec (pair, assembly seconds)"""

    def __init__(self, k0, media):
        if not (np.isfinite(k0) and np.real(k0) > 0):
            raise ValueError('k0: finite, > 0')
        self.k0, self.media = k0, list(media)
        ke = [medium(k0, eps, mu) for eps, mu in media]
        self.k, self.eta = [k for k, _ in ke], [eta for _, eta in ke]
        self.parts, self._built = [], False

    def add(self, S, face, label=None):
        """Surface S as face; its normal points to face.plus.  With label (nt,): face is a list and triangle t
        is face[label[t]] (_interface)."""
        if self.parts and (S.curved, S.p) != (self.parts[0][0].curved, self.parts[0][0].p):
            raise ValueError('all parts flat or all curved, one p')
        faces = [face] if label is None else list(face)
        for F in faces:
            if not isinstance(F, Face):
                raise TypeError('add: a Face, or a list of Face with a label for each triangle')
            if max(F.plus, F.minus) >= len(self.k):
                raise ValueError('region %d: the model has %d' % (max(F.plus, F.minus), len(self.k)))
        if label is not None:
            label = np.asarray(label)
            if not (label.shape == (S.nt,) and label.dtype.kind in 'iu' and np.isin(label, range(len(faces))).all()):
                raise ValueError('label: one integer for each triangle, 0 to %d' % (len(faces) - 1))
        self.parts.append((S, faces, label))
        self._built = False

    def build(self):
        """All triangles in one surface; current sets, slots per region, coefficient tables."""
        if not self.parts:
            raise ValueError('model with no part: add a surface')
        self._surface()
        self._gt, self._gm, self._bd = None, {}, {}
        self.sets = []
        for S, faces, label, gt, v0 in self._joined():
            n = len(self.sets)
            if label is not None:
                for lb in _groups(faces, label):                # one interface call per metal (type, law)
                    self.sets += self._interface(S, faces, lb, gt)
            else:
                self.sets += faces[0].form(self, S, faces[0], gt)
            for st in self.sets[n:]:
                st.edge = st.edge + [v0, v0, 0, 0]              # points of the model
        self._cps_side()
        self._number(self._junctions())
        self._region_slots()
        self._coefficients()
        self._built = True

    def _surface(self):
        """Identity surface S of all parts (t0, v0: first triangle, point of each); shared vertices bitwise equal
        (kernel classes)."""
        S0 = self.parts[0][0]
        self.curved, self.p, self.nbf = S0.curved, S0.p, S0.nbf
        x = np.concatenate([S.x for S, _, _ in self.parts])
        if len(self.parts) > 1:
            P, gid, tv = self._vertices()
            first = np.full(gid.max() + 1, len(P))
            np.minimum.at(first, gid, np.arange(len(P)))
            x = x.reshape(len(x), -1, 3).copy()
            x[:, :3] = P[first[tv]]
            x = x.reshape(len(x), -1)
        tab = S0.tab if self.curved else np.concatenate([S.tab for S, _, _ in self.parts])
        self.t0 = np.cumsum([0] + [S.nt for S, _, _ in self.parts])
        self.v0 = np.cumsum([0] + [len(S.P) for S, _, _ in self.parts])
        nt = self.t0[-1]
        ident = np.arange(1, nt*self.nbf + 1, dtype=np.int32).reshape(nt, self.nbf)
        self.S = en.Surface(x, tab, ident, nt*self.nbf, self.p, self.curved, S0.fam)

    def _number(self, nj):
        """Offsets of the sets, then the nj junction unknowns."""
        off = 0
        for st in self.sets:
            st.off, off = off, off + st.N
        for st in self.sets:
            for row, a, n, sg in st.jdof:
                st.dof[row, a] = sg*(off + n + 1 - st.off)
        self.N, self.nset = off + nj, off

    def _cps_side(self):
        """st.outer of the CPS sets: the side region (+1 plus, -1 minus) outside the closed surface of the set
        (triangles that share vertices): the region whose volume, bounded by it, is negative (region)."""
        cps = [st for st in self.sets if st.face.ie == 'CPS' and st.face.type == 'PEN']
        if not cps:
            return
        from scipy.sparse import coo_matrix
        from scipy.sparse.csgraph import connected_components
        tv = self._vertices()[2]
        nt, nv = len(tv), tv.max() + 1
        body = connected_components(coo_matrix((np.ones(3*nt), (np.repeat(np.arange(nt), 3), nt + tv.ravel())),
                                               (nt + nv, nt + nv)), False)[1][:nt]
        _, _, vol, rep = self._boundary(2)
        v = np.zeros((body.max() + 1, len(self.k)))
        np.add.at(v, np.repeat(body, rep), vol)
        for st in cps:
            inward = np.unique(v[body[st.own], st.face.minus] < 0)
            if len(inward) > 1:
                raise ValueError('CPS: normals of one face point in and out: one part per body')
            st.outer = -1 if inward[0] else 1

    def _region_slots(self):
        """slots[r]: (tri, set, unknowns) of the set rows with a side in region r, sorted by triangle."""
        self.slots = []
        for r in range(len(self.k)):
            tri, cset, dof = [], [], []
            for c, st in enumerate(self.sets):
                if st.side(r):
                    d = st.dof.astype(np.int64)
                    tri.append(st.tri)
                    cset.append(np.full(len(d), c))
                    dof.append(np.where(d != 0, np.sign(d)*(np.abs(d) + st.off), 0))
            if tri:
                tri, cset, dof = np.concatenate(tri), np.concatenate(cset), np.concatenate(dof)
                o = np.argsort(tri, kind='stable')
                self.slots.append((tri[o], cset[o], dof[o]))
            else:
                self.slots.append((np.zeros(0, int), np.zeros(0, int), np.zeros((0, self.nbf), int)))

    def _coefficients(self):
        """Tables coef, cproj, wrhs from the rows of each set (ROWS)."""
        nreg, ncset = len(self.k), len(self.sets)
        self.coef = np.zeros((nreg, ncset, ncset, 6), complex)   # L, nL, K, nK, i4K, i4nK of each set pair
        self.cproj = np.zeros((nreg, ncset, ncset, 6), complex)  # projected impedance m of column set b
        self.wrhs = np.zeros((nreg, ncset, 4), complex)          # weights of <t,E>/ETA0, <t,H>, <nxt,E>/ETA0, <nxt,H>
        for r in range(nreg):
            for a, A in enumerate(self.sets):
                if A.sigma(r):
                    ROWS[A.rows](self, r, a, A, A.side(r))
        for c, A in enumerate(self.sets):                      # film: mean rows get the sheet jumps, Eq. (msheet)
            if A.ms is not None:
                ra, jm, mm = A.ms
                row = mm if A.kind == 'J' else jm              # n x (H_a - H_b) = J_s, (E_a - E_b)_t = n x M_s
                self.coef[ra, row, c, IK] -= 2*self.coef[:, row, c, IK].sum()

    def _rows_field(self, r, a, A, sa):
        """Field rows of set a (side sa = (sigma, tau)) against the sets in region r: PMCHWT, EFIE, MFIE, CFIE;
        PS, CPS: J row in one region only (E, CPS: E and n x H), M row in the other one only (H) (_roww); a
        set at a junction edge that is not plain (metal rims too): both rows in both regions at 1/2 (_psmix,
        _roww)."""
        w = self._roww(A, r)
        if not w:
            return
        self.wrhs[r, a] = w*np.array(self._row(A, r, *sa))
        for b, B in enumerate(self.sets):
            sb = B.sigma(r)
            if not sb:
                continue
            same = (a if A.base is None else A.base) == (b if B.base is None else B.base)
            g, tw = self._twin(B, r)
            far = 1 - 2*(A.face.ie in ('PS', 'CPS'))        # one region: trace from the far side (no field)
            self.coef[r, a, b] = w*g*self._pair(A, B, r, sa[0]*sb, sa[1], same)
            self.coef[r, a, b, IK] *= far
            if A.mown == b:                                 # E_t = tau n x M on the side of A
                self.coef[r, a, b, IK] += sa[1]
            if tw:                                          # twin of B (RT projection): K jump, E_t
                cM = self._pair(A, B, r, sa[0]*sb, sa[1], False, tw)
                cM[IK] *= far
                cM[IK] += self._weights(A, r)[0]*sa[1] if a == b and B.ps is None else 0
                self.cproj[r, a, b] = w*cM

    @staticmethod
    def _roww(A, r):
        """Weight of the field row of set A in region r.  PS, CPS: 1 for the J row in the plus region (CPS: the outer
        region, _cps_side) and the M row in the other one, else 0; a region in A.mix (_psmix): 1/2 for both.  Seam
        set: its weights roww.  Other rows: 1."""
        if A.roww is not None:
            return A.roww.get(r, 0.0)
        if A.face.ie in ('PS', 'CPS'):
            on = r in A.mix or r == (A.face.plus if (A.kind == 'J') == (A.outer > 0) else A.face.minus)
            return on*(0.5 if r in A.mix else 1.0)
        return 1.0

    @staticmethod
    def _cps(A, r):
        """True if the row of set A in region r is the combined CPS row: CPS J row, r not mixed."""
        return A.face.ie == 'CPS' and A.kind == 'J' and r not in A.mix

    def _weights(self, A, r):
        """(w1, w2): weights of the field IE and of the n x field IE of a PEC or PMC row in region r."""
        face, rho = A.face, self.eta[r]/ETA0
        rho = rho if A.kind == 'J' else 1/rho
        al = dict(EFIE=1.0, MFIE=0.0, CFIE=face.alpha, CPS=face.alpha)[face.ie]
        return al, (1 - al)*rho

    def _row(self, A, r, sig, tau):
        w1, w2 = (1, 0) if A.face.type == 'PEN' and not self._cps(A, r) else self._weights(A, r)
        return [sig*w1, 0, 0, -sig*tau*w2] if A.kind == 'J' else [0, sig*w1, sig*tau*w2, 0]

    def _pair(self, A, B, r, s, tau, same, bkind=None):
        """Coefficients (L, nL, K, nK, i4K, i4nK) of row set A against column set B (as bkind) in region r;
        s: sigma_A sigma_B; tau: side of A (+1 normal side)."""
        c = np.zeros(6, complex)
        e, bJ = self.eta[r]/ETA0, (bkind or B.kind) == 'J'
        if A.face.type == 'PEN' and not self._cps(A, r):
            w1, w2 = 1.0, 0.0
        else:
            w1, w2 = self._weights(A, r)
        if A.kind == 'J':                                      # E rows: eta L J + K M, over ETA0
            c[L] += w1*s*(e if bJ else 0)
            c[K] += w1*s*(0 if bJ else 1)
            c[NK] += w2*tau*s*(1 if bJ else 0)                 # <n x t, H>: K J - L M/eta
            c[NL] += w2*tau*s*(0 if bJ else -1/e)
        else:                                                  # H rows: -K J + L M/eta
            c[K] += w1*s*(-1 if bJ else 0)
            c[L] += w1*s*(0 if bJ else 1/e)
            c[NL] += w2*tau*s*(e if bJ else 0)                 # <n x t, E>: eta L J + K M
            c[NK] += w2*tau*s*(0 if bJ else 1)
        c[IK] = -0.5*tau*c[K]                                  # jump of K on the side of A
        c[INK] = -0.5*tau*c[NK] + (w2 if same else 0)          # and <t, J> (<t, M>) of the n x IE
        return c

    def fill(self, order=0, nthreads=0):
        """Z (N, N) complex, Fortran order; self.sec: pair and assembly seconds.  The fields of the projected m
        (Eq. ibcP) come in row stripes and the sheet mean fields (Eq. npsheet) in column stripes of at most
        STRIPE bytes (_stripes) and go into Z at once: no second matrix.  Both in one region: row stripes."""
        if not self._built:
            self.build()
        Z = np.zeros((self.N, self.N), complex, order='F')
        pro = self.cproj.any()
        nps = [a for a, A in enumerate(self.sets) if A.nps is not None]
        # coefficients of the stripes: m fields; mean fields of the sheets nps, of projected m and of all sets
        c_stripe = [self.cproj] if pro else []
        if nps:
            c_stripe += [self._cavg(nps, True), self._cavg(nps)] if pro else [self._cavg(nps)]
        sec = np.zeros(2)
        for r in range(len(self.k)):
            if not any(c[r].any() for c in c_stripe):              # no stripe: all rows of the region
                rows = np.zeros((len(self.k), 2), np.int32)        # pmb_fill skips a region with an empty range
                rows[r, 1] = len(self.slots[r][0])
                sec += en.fill(Z, self.S, self.k, self.slots, self.coef, order, nthreads, rows=rows)
                continue
            if pro:
                sec += self._fill_rows(Z, r, [self.coef] + c_stripe, nps, order, nthreads)
            else:
                sec += self._fill_columns(Z, r, c_stripe[0], nps, order, nthreads)
        for a in nps:
            self._npsheet_direct(Z, a)
        self.sec = tuple(sec)
        self._bcrows(Z)                                         # last: rim rows are Gram rows only
        self._npol(Z)
        return Z

    def _fill_columns(self, Z, r, c_mean, nps, order, nthreads):
        """Region r with sheet mean fields (coefficients c_mean) in column stripes; (pair s, assembly s)."""
        on = np.flatnonzero(c_mean[r].any(axis=(1, 2)))     # row sets with mean fields
        tri, cset, dof = self.slots[r]
        v = np.unique(np.abs(dof[np.isin(cset, on)]))
        v = v[v > 0] - 1                                # rows of the stripe
        rmap = np.full(self.N, -1, np.int32)
        rmap[v] = np.arange(len(v))
        rows = np.zeros((len(self.k), 2), np.int32)
        rows[r, 1] = len(tri)
        cols, sec = np.zeros_like(rows), np.zeros(2)
        for g0, g1, u in self._stripes(r, len(v)):
            cols[r] = g0, g1
            cmap = np.full(self.N, -1, np.int32)
            cmap[u] = np.arange(len(u))
            st = np.zeros((len(v), len(u)), complex, order='F')
            sec += en.fill(Z, self.S, self.k, self.slots, np.concatenate([self.coef, c_mean], -1), order,
                           nthreads, st, rows, rmap, cols, cmap)
            for a in nps:
                self._npsheet(Z, a, st, u, rmap)
        return sec

    def _fill_rows(self, Z, r, cf, nps, order, nthreads):
        """Region r with projected m in row stripes; cf: coefficients of Z, of the m fields and, with sheets, of
        their mean fields (m projected, then all); (pair s, assembly s)."""
        rows, sec = np.zeros((len(self.k), 2), np.int32), np.zeros(2)
        for g0, g1, u in self._stripes(r):
            rows[r] = g0, g1
            rmap = np.full(self.N, -1, np.int32)
            rmap[u] = np.arange(len(u))
            st = [np.zeros((len(u), self.N), complex, order='F') for _ in cf[1:]]
            sec += en.fill(Z, self.S, self.k, self.slots, np.concatenate(cf, -1), order, nthreads, st,
                           rows, rmap)                         # one pass: Z and every stripe
            self._project(Z, st[0], u)                         # Z_J += c Z_M G^-1 X
            if nps:                                            # sheet mean fields with m projected
                self._project(st[2], st[1])
            for a in nps:
                self._npsheet(Z, a, st[-1], u)
        return sec

    def _stripes(self, r, n=None):
        """Stripes of region r: (g0, g1, u), triangle groups [g0, g1) of its slots and their unknowns u
        (0-based, sorted); at most STRIPE bytes of n (None: N) entries per unknown (one group at least)."""
        tri, _, dof = self.slots[r]
        g = np.flatnonzero(np.r_[True, tri[1:] != tri[:-1], True])
        nmax, g0 = max(1, en.STRIPE//(16*max(1, self.N if n is None else n)*self.nbf)), 0     # slots per stripe
        while g0 < len(g) - 1:
            g1 = max(g0 + 1, int(np.searchsorted(g, g[g0] + nmax, 'right')) - 1)
            u = np.unique(np.abs(dof[g[g0]:g[g1]]))
            yield g0, g1, u[u > 0] - 1
            g0 = g1

    def _gmat(self, A, C, q):
        """<f_A, T_q f_C> (q: 0 <f, f>, 1 <f, n x f>, 2 <div f, div f>) sparse, with its unknown rows and columns
        (cached per build; sets on the same slot rows share it)."""
        key = (id(A.tri), id(A.dof), id(C.tri), id(C.dof), q)
        if key not in self._gm:
            import scipy.sparse as sp
            row, col, val, ca, cc = self._triplets(A, C, q)
            self._gm[key] = (sp.csc_matrix((val, (row, col)), shape=(len(ca), len(cc))), ca - A.off, cc - C.off)
        M, ca, cc = self._gm[key]
        return M, A.off + ca, C.off + cc

    def _lu(self, A):
        """Sparse LU (en.Gram) of <f, f> of set A (cached per build)."""
        key = (id(A.tri), id(A.dof), 'lu')
        if key not in self._gm:
            self._gm[key] = en.Gram(self._gmat(A, A, 0)[0])
        return self._gm[key]

    def _space(self, S):
        """Functions of set S: unknown columns (0-based; junction functions included) and, per slot row,
        their index in that list (-1: none) and sign."""
        a = np.abs(S.dof.astype(np.int64)) - 1
        cols = np.unique(a[a >= 0])
        idx = np.where(a >= 0, np.searchsorted(cols, np.maximum(a, 0)), -1)
        return S.off + cols, idx, np.sign(S.dof)

    def _triplets(self, B, C, q):
        """(row, col, value) of <f_B, T_q f_C> (q of _gmat) over the slot rows of B and C on one triangle
        (local indices into the columns cb, cc of B and C; numpy only, no loop over triangles)."""
        cb, ib, sb = self._space(B)
        cc, ic, sc = self._space(C)
        o = np.argsort(C.tri, kind='stable')
        lo, hi = np.searchsorted(C.tri[o], B.tri, 'left'), np.searchsorted(C.tri[o], B.tri, 'right')
        n = hi - lo                                            # slot rows of C on the triangle of row i of B
        i = np.repeat(np.arange(len(B.tri)), n)
        j = o[np.arange(n.sum()) - np.repeat(np.cumsum(n) - n, n) + np.repeat(lo, n)]
        on = (ib[i] >= 0)[:, :, None] & (ic[j] >= 0)[:, None]
        V = sb[i][:, :, None]*sc[j][:, None]*self._tables(B.tri)[q][B.tri[i]]
        return (np.broadcast_to(ib[i][:, :, None], on.shape)[on], np.broadcast_to(ic[j][:, None], on.shape)[on],
                V[on].astype(complex), cb, cc)

    def _tables(self, tri):
        """Gram tables (3, nt, nbf, nbf) of _gram_tri: (G_t, X_t, D_t) per triangle, computed for tri on
        first use (cached per build)."""
        if self._gt is None:
            self._gt = np.zeros((3, len(self.S.x), self.nbf, self.nbf))
            self._gok = np.zeros(len(self.S.x), bool)
        t = np.unique(tri)
        new = t[~self._gok[t]]
        if len(new):
            self._gt[:, new] = self._gram_tri(new)
            self._gok[new] = True
        return self._gt

    def _quad(self, n):
        """Gauss-Legendre rule (n points per axis) on the collapsed square: points u (nq, 2), weights.
        The points of quad.tri_rule to rounding: not bit-equal, do not merge."""
        s, w = np.polynomial.legendre.leggauss(n)
        s, w = (s + 1)/2, w/2
        a, b = np.meshgrid(s, s, indexing='ij')
        return np.stack([a.ravel(), (b*(1 - a)).ravel()], 1), np.outer(w*(1 - s), w).ravel()

    def _at(self, tri, u, wq):
        """Triangle functions of the triangles tri at reference points u (weights wq; Piola: f dS = J fh du,
        div f dS = divh fh du): points x (nt, nq, 3), f (nt, nbf, nq, 3), div (nt, nbf, nq), unit normals n
        (nt, nq, 3), weights W (nt, nq) of f and div, and J.  Flat: f, div physical, W in dS, J = 1.  Curved:
        f dS/du, divh, W in du, J = |y_u x y_v|."""
        if not self.curved:
            val, jac = RT(self.p).eval(u)
            V = self.S.x[tri].reshape(-1, 3, 3)
            f, div, _, n, D = physical(V, val, jac, self.nbf, self.p)
            x = V[:, None, 0] + np.einsum('qi,tic->tqc', u, V[:, 1:] - V[:, None, 0])
            return x, f, div, np.broadcast_to(n[:, None], x.shape), wq[None]*D[:, None], 1.0
        c, yu, yv = _curved_frame(self.S.x[tri], u)
        x = np.einsum('qm,tmc->tqc', monomials(u, 2), c)
        nr = np.cross(yu, yv)
        jd = np.linalg.norm(nr, axis=2)
        val, dh = RefRT(self.p).eval(u)                             # (nbf, nq, 2), (nbf, nq)
        f = val[None, ..., :1]*yu[:, None] + val[None, ..., 1:]*yv[:, None]
        return (x, f, np.broadcast_to(dh[None], (len(tri),) + dh.shape), nr/jd[..., None],
                np.broadcast_to(wq[None], jd.shape), jd)

    def _gram_tri(self, tri):
        """<f_a, f_b>, <f_a, n x f_b>, <div f_a, div f_b> (len(tri), nbf, nbf) per triangle function;
        Gauss-Legendre on the collapsed square (curved: exact up to the rational 1/|J|, 1e-14 here; flat:
        exact)."""
        _, f, div, n, W, J = self._at(tri, *self._quad(self.p + 8))
        W, nf = W/J, np.cross(n[:, None], f)
        return (np.einsum('tq,taqc,tbqc->tab', W, f, f), np.einsum('tq,taqc,tbqc->tab', W, f, nf),
                np.einsum('tq,taq,tbq->tab', W, div, div))

    def _sub(self, r):
        """Identity surface of the triangles of region r (one unknown per triangle function) and its rows."""
        tri = np.unique(self.slots[r][0])
        x = self.S.x[tri]
        tab = self.S.tab if self.curved else self.S.tab[tri]
        ident = np.arange(1, len(tri)*self.nbf + 1, dtype=np.int32).reshape(-1, self.nbf)
        return en.Surface(x, tab, ident, len(tri)*self.nbf, self.p, self.curved, self.S.fam), tri

    def region(self, pts, n=4):
        """Region of each point (np,), -1 inside a body with no field.  Winding number w_r of the boundary of
        each region r, its normals out of r (side plus: -, minus: +; a sheet cancels): w_r = 1 in a bounded r,
        0 in an unbounded r (signed volume <= 0) and -1 out of it.  Curved triangles: n x n flat pieces of the
        map.  ValueError: a point on a surface, in the layer between a curved face and its pieces, or a region with
        an open boundary (a face with a rim)."""
        q, layer, rim = self._regions(pts, n)
        if layer.any():
            raise ValueError('region: a point nearer to a curved face than its chord height: give the region')
        if rim.any():
            raise ValueError('region: the boundary of a region is not closed: give the region')
        return q

    def _regions(self, pts, n=4):
        """Region of each point (region), and where it is not known: masks layer (curved face) and rim (open
        boundary).  One winding number per ball without a surface (_balls); curved: flat triangles first, their n x n
        pieces for the points nearer than both chord heights."""
        if not self._built:
            self.build()
        pts = np.atleast_2d(np.asarray(pts, float))
        w, layer, sag = np.zeros((len(pts), len(self.k))), np.ones(len(pts), bool), 0
        if self.curved:                                        # piece to map: <= 4/3 of the chord height/m^2
            x = self.S.x.reshape(-1, 6, 3)
            sag = np.linalg.norm(x[:, 3:] - (x[:, [1, 2, 0]] + x[:, [2, 0, 1]])/2, axis=2).max(1)
        n = n if self.curved else 1
        for m in sorted({1, n}):
            i = np.flatnonzero(layer)
            if not len(i):
                break
            X, sgn, _, rep = self._boundary(m)
            tol = np.repeat(4/3*sag*(1/m**2 + (m < n)/n**2), rep) + 1e-9*np.ptp(X.reshape(-1, 3), 0).max()
            one, ball = np.unique(_balls(pts[i], X, tol), return_inverse=True)
            wi, on, corner = _winding(pts[i[one]], X, sgn)
            if (corner | on & (not self.curved)).any():
                raise ValueError('region: a point on a surface')
            if self.curved:
                on |= [_touches(p, X, tol) for p in pts[i[one]]]
            w[i], layer[i] = wi[ball], on[ball]
        rim = (np.abs(w - np.round(w)) > 1e-6).any(1) & ~layer
        inside = (np.round(w) == np.where(self._boundary(n)[2].sum(0) > 0, 1, 0)) & self._faced
        if (inside.sum(1) > 1)[~layer & ~rim].any():
            raise ValueError('region: regions overlap')
        return np.where(inside.any(1), inside.argmax(1), -1), layer, rim

    def _boundary(self, n):
        """Flat pieces X (m, 3, 3) of all triangles (_pieces), their signs sgn (m, nreg) as boundary of each region
        (normal out of it: 1), signed volumes (m, nreg), pieces per triangle (cached per build); _faced: regions
        with a face."""
        if n in self._bd:
            return self._bd[n]
        X, rep = self._pieces(n)
        pm = []                                                # (plus, minus) per piece
        for S, faces, lab in self.parts:
            fl = np.array([(F.plus, F.minus) for F in faces])
            pm.append(fl[np.zeros(S.nt, int) if lab is None else lab])
        pm = np.concatenate(pm)
        self._faced = np.isin(np.arange(len(self.k)), pm)
        pm = np.repeat(pm, rep, axis=0)
        sgn = np.stack([(pm[:, 1] == r).astype(float) - (pm[:, 0] == r) for r in range(len(self.k))], 1)
        vol = np.einsum('tc,tc->t', X[:, 0], np.cross(X[:, 1], X[:, 2]))[:, None]*sgn/6
        self._bd[n] = X, sgn, vol, rep
        return self._bd[n]

    def _map(self, tri):
        """Coefficients (nt, 6, 3) of the monomials 1, u, v, u^2, uv, v^2 in the map of the triangles tri."""
        if self.curved:
            return _curved_frame(self.S.x[tri], CORNERS[:1])[0]
        V = self.S.x[tri].reshape(-1, 3, 3)
        return np.concatenate([V[:, :1], V[:, 1:] - V[:, :1], np.zeros_like(V)], 1)

    def _graded(self, tri, pts, u, wq):
        """(row, points, weights) for each row of tri with a point of pts nearer than NEAR of its size: the reference
        triangle is cut in four until each part is farther than that; rule u, wq on each part."""
        from scipy.spatial import cKDTree
        tree, c = cKDTree(pts), self._map(tri)
        row, part = np.arange(len(tri)), np.tile(CORNERS, (len(tri), 1, 1))
        rows, parts = [], []
        while len(row):
            x = np.einsum('mqk,mkc->mqc', monomials(np.concatenate([part, part.mean(1, keepdims=True)], 1), 2), c[row])
            size = np.linalg.norm(x[:, :3] - x[:, [1, 2, 0]], axis=2).max(1)
            cut = NEAR*size > tree.query(x.reshape(-1, 3))[0].reshape(-1, 4).min(1)
            rows.append(row[~cut])
            parts.append(part[~cut])
            V, row = part[cut], np.tile(row[cut], 4)
            M = (V + V[:, [1, 2, 0]])/2
            part = np.concatenate([M] + [np.stack([V[:, i], M[:, i], M[:, i - 1]], 1) for i in range(3)])
        row, V = np.concatenate(rows[1:] or rows[:1]), np.concatenate(parts[1:] or parts[:1])
        for t in np.unique(row) if len(rows) > 1 else ():
            E = V[row == t][:, 1:] - V[row == t][:, :1]
            yield (t, (V[row == t][:, :1] + np.einsum('qi,mic->mqc', u, E)).reshape(-1, 2),
                   np.outer(np.abs(np.linalg.det(E)), wq).ravel())

    def _pieces(self, n):
        """Corners (m, 3, 3) of the flat pieces of all triangles (curved: n x n each) and pieces per triangle.
        Order of the pieces: not that of view.split."""
        if not self.curved:
            return self.S.x.reshape(self.S.nt, -1, 3)[:, :3], 1
        I, J = np.meshgrid(np.arange(n + 1), np.arange(n + 1), indexing='ij')
        ok = I + J <= n
        s = np.arange(n + 1)/n
        uv = np.stack([s[I[ok]], s[J[ok]]], 1)
        idx = -np.ones((n + 1, n + 1), int)
        idx[I[ok], J[ok]] = np.arange(ok.sum())
        sub = [(idx[i, j], idx[i + 1, j], idx[i, j + 1]) for i in range(n) for j in range(n - i)]
        sub += [(idx[i + 1, j], idx[i + 1, j + 1], idx[i, j + 1]) for i in range(n) for j in range(n - 1 - i)]
        Y = np.einsum('qm,tmc->tqc', monomials(uv, 2), self._map(slice(None)))
        return Y[:, np.array(sub)].reshape(-1, 3, 3), len(sub)

    def currents(self, x, r):
        """J, M per triangle function (n,) of the currents that radiate in region r, on its identity surface."""
        Sr, tri = self._sub(r)
        stri, sset, sdof = self.slots[r]
        row, u, sgn = np.searchsorted(tri, stri), np.abs(sdof) - 1, np.sign(sdof)
        J, M = np.zeros((2, len(tri), self.nbf), complex)
        for c in np.unique(sset):
            st, s = self.sets[c], sset == c
            sig = st.sigma(r)
            g, tw = self._twin(st, r)
            parts = [(st.kind, sig*g, x, 0)]
            if tw and sig:
                parts.append((tw, sig, self.mproj(x, st), st.off))
            for kind, w, y, off in parts:
                v = np.where(u[s] >= 0, sgn[s]*y[np.maximum(u[s] - off, 0)], 0)*w      # u < 0: no function
                np.add.at(*((J, row[s], v) if kind == 'J' else (M, row[s], ETA0*v)))
        return Sr, J.ravel(), M.ravel()

    def far(self, x, rhat, r=0, order=0, nthreads=0, sources=()):
        """Far field F (nd, 3) in region r of the surface currents and the known currents of the sources (Gap line
        currents): E = F e^{ik r}/r.  Incident fields are not in F."""
        Sr, J, M = self.currents(x, r)
        F = en.far_field(Sr, self.k[r], self.eta[r], J, M, rhat, order, nthreads)
        rhat = np.asarray(rhat, float).reshape(-1, 3)
        for s in sources:
            F = s._add_far(self, r, rhat, F)
        return F

    def intensity(self, x, rhat, r=0, order=0, nthreads=0, sources=()):
        """Radiation intensity U (nd,) = |F|^2/(2 eta), W/sr, of far in the lossless region r."""
        return (np.abs(self.far(x, rhat, r, order, nthreads, sources))**2).sum(1)/(2*self.eta[r].real)

    def fields(self, x, pts, r, sources=(), order=0, nthreads=0):
        """E, H (np, 3) in region r at points off the surfaces: surface currents and the sources (incident
        fields of region r, Gap line currents)."""
        Sr, J, M = self.currents(x, r)
        E, H = en.fields(Sr, self.k[r], self.eta[r], J, M, pts, order, nthreads)
        pts = np.atleast_2d(pts)
        for s in sources:
            E, H = s._add_fields(self, r, pts, E, H)
        return E, H


def _balls(pts, X, tol):
    """For each point the index of a point p that stands for it (itself, or p with the point in the largest ball about p
    that is farther than tol (m,) from the circumscribed balls of the triangles X (m, 3, 3)): equal winding numbers."""
    c = X.mean(1)
    h = np.linalg.norm(X - c[:, None], axis=2).max(1) + tol
    rep = np.full(len(pts), -1)
    for i, p in enumerate(pts):
        if rep[i] < 0:
            rep[(rep < 0) & (np.linalg.norm(pts - p, axis=1) < (np.linalg.norm(c - p, axis=1) - h).min())] = i
            rep[i] = i
    return rep


def _winding(pts, X, sgn):
    """Winding numbers (np, nr) at pts of the triangles X (m, 3, 3) with signs sgn (m, nr): solid angles over 4 pi;
    masks (np,): on (in a triangle), corner (at a node)."""
    size = np.ptp(X.reshape(-1, 3), 0).max()
    w, on, corner = np.zeros((len(pts), sgn.shape[1])), np.zeros(len(pts), bool), np.zeros(len(pts), bool)
    nc = max(1, en.STRIPE//(200*len(X)))                     # 200: bytes per point and triangle
    for p0 in range(0, len(pts), nc):
        a = X[None] - pts[p0:p0 + nc, None, None]              # (np, m, 3, 3)
        la = np.linalg.norm(a, axis=3)
        num = np.einsum('ptc,ptc->pt', a[:, :, 0], np.cross(a[:, :, 1], a[:, :, 2]))
        den = (la[..., 0]*la[..., 1]*la[..., 2] + np.einsum('ptc,ptc->pt', a[:, :, 0], a[:, :, 1])*la[..., 2]
               + np.einsum('ptc,ptc->pt', a[:, :, 1], a[:, :, 2])*la[..., 0]
               + np.einsum('ptc,ptc->pt', a[:, :, 2], a[:, :, 0])*la[..., 1])
        on[p0:p0 + nc] = ((np.abs(num) <= 1e-9*la.prod(-1)) & (den <= 1e-9*la.prod(-1))).any(1)
        corner[p0:p0 + nc] = (la.min(-1) <= 1e-9*size).any(1)
        w[p0:p0 + nc] = 2*np.arctan2(num, den) @ sgn/(4*np.pi)
    return w, on, corner


def _touches(p, X, tol):
    """True if the point p is within tol (m,) of one of the triangles X (m, 3, 3)."""
    c = X.mean(1)
    k = np.linalg.norm(p - c, axis=1) <= tol + np.linalg.norm(X - c[:, None], axis=2).max(1)
    a = X[k] - p
    e = a[:, [1, 2, 0]] - a
    s = np.clip(-np.einsum('tlc,tlc->tl', a, e)/np.einsum('tlc,tlc->tl', e, e), 0, 1)
    d = np.linalg.norm(a + s[..., None]*e, axis=2).min(1)      # to the edges
    n = np.cross(e[:, 0], e[:, 1])
    over = (np.einsum('tlc,tc->tl', np.cross(a, e), n) >= 0).all(1)          # foot of p in the triangle
    h = np.abs(np.einsum('tc,tc->t', a[:, 0], n))/np.linalg.norm(n, axis=1)
    return bool((np.where(over, h, d) <= tol[k]).any())


ROWS = {'field': Model._rows_field, 'gram': Model._rows_gram, 'sheet': Model._rows_sheet}   # row kind -> rows


def directions(nth=24, nph=None):
    """Gauss-Legendre x uniform grid: unit vectors (P, 3), weights (P,) summing to 4 pi."""
    nph = nph or 2*nth
    x, w = np.polynomial.legendre.leggauss(nth)
    T, P = np.meshgrid(np.arccos(x), 2*np.pi*np.arange(nph)/nph, indexing='ij')
    W = np.repeat(w, nph)*2*np.pi/nph
    T, P = T.ravel(), P.ravel()
    return np.stack([np.sin(T)*np.cos(P), np.sin(T)*np.sin(P), np.cos(T)], 1), W


def polar(theta, phi):
    """Unit vectors (..., 3) at the angles theta from z and phi from x, in deg (arrays that broadcast)."""
    th, ph = np.radians(theta), np.radians(phi)
    return np.stack([np.sin(th)*np.cos(ph), np.sin(th)*np.sin(ph), np.cos(th)*np.ones_like(ph)], -1)
