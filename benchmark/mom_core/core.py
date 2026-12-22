"""Model: parts, current sets, coefficient tables, fill, Gram matrices, currents, fields."""
import numpy as np

import engine as en
from engine import IK, INK, K, L, NK, NL
from faces import Forms, _groups
from geometry import _curved_frame
from junctions import Junctions, _merge
from media import ETA0, medium
from sheets import Sheets
from sources import Excitations


class Model(Forms, Sheets, Junctions, Excitations):
    """Region model (model.py)."""

    def __init__(self, k0, media):
        self.k0, self.media = k0, list(media)
        ke = [medium(k0, eps, mu) for eps, mu in media]
        self.k, self.eta = [k for k, _ in ke], [eta for _, eta in ke]
        self.parts, self._grams, self._gt, self._gm = [], {}, None, {}

    def add(self, S, face, label=None):
        """Surface S as face; its normal points to face.plus.  With label (nt,): face is a list and triangle t
        is face[label[t]] (_interface)."""
        if self.parts and (S.curved, S.p) != (self.parts[0][0].curved, self.parts[0][0].p):
            raise ValueError('all parts flat or all curved, one p')
        self.parts.append((S, [face] if label is None else list(face), None if label is None else np.asarray(label)))
        self._built = False

    def build(self):
        """All triangles in one surface; current sets, slots per region, coefficient tables."""
        S0 = self.parts[0][0]
        self.curved, self.p, self.nbf = S0.curved, S0.p, S0.nbf
        self._grams, self._gt, self._gm = {}, None, {}
        x = np.concatenate([S.x for S, _, _ in self.parts])
        if len(self.parts) > 1:                                # shared vertices bitwise equal (kernel classes)
            P = np.concatenate([S.P for S, _, _ in self.parts])
            gid = _merge(P, 1e-9*(np.ptp(P, 0).max() or 1.0))
            first = np.full(gid.max() + 1, len(P))
            np.minimum.at(first, gid, np.arange(len(P)))
            v0 = np.cumsum([0] + [len(S.P) for S, _, _ in self.parts])
            V = np.concatenate([P[first[gid[v0[f] + S.T]]] for f, (S, _, _) in enumerate(self.parts)])
            x = x.reshape(len(x), -1, 3).copy()
            x[:, :3] = V
            x = x.reshape(len(x), -1)
        tab = S0.tab if self.curved else np.concatenate([S.tab for S, _, _ in self.parts])
        self.t0 = np.cumsum([0] + [S.nt for S, _, _ in self.parts])
        nt = self.t0[-1]
        ident = np.arange(1, nt*self.nbf + 1, dtype=np.int32).reshape(nt, self.nbf)
        self.S = en.Surface(x, tab, ident, nt*self.nbf, self.p, self.curved, S0.fam)
        self.sets = []
        for f, (S, faces, label) in enumerate(self.parts):
            t0 = self.t0[f]
            if label is not None:
                for lb in _groups(faces, label):                # one interface call per metal (type, law)
                    self.sets += self._interface(S, faces, lb, t0)
                continue
            self.sets += faces[0].form(self, S, faces[0], t0)
        nj = self._junctions()
        off = 0
        for st in self.sets:
            st.off, off = off, off + st.N
        for st in self.sets:                                   # junction unknowns after all sets
            for row, a, n, sg in st.jdof:
                st.dof[row, a] = sg*(off + n + 1 - st.off)
        self.N, self.nset, ncls, nreg = off + nj, off, len(self.sets), len(self.k)
        self.slots = []
        for r in range(nreg):
            tri, cls, dof = [], [], []
            for c, st in enumerate(self.sets):
                if any(rr == r for rr, _, _ in st.sides):
                    d = st.dof.astype(np.int64)
                    tri.append(st.tri)
                    cls.append(np.full(len(d), c))
                    dof.append(np.where(d != 0, np.sign(d)*(np.abs(d) + st.off), 0))
            if tri:
                tri, cls, dof = np.concatenate(tri), np.concatenate(cls), np.concatenate(dof)
                o = np.argsort(tri, kind='stable')
                self.slots.append((tri[o], cls[o], dof[o]))
            else:
                self.slots.append((np.zeros(0, int), np.zeros(0, int), np.zeros((0, self.nbf), int)))
        self.coef = np.zeros((nreg, ncls, ncls, 6), complex)   # L, nL, K, nK, i4K, i4nK of each set pair
        self.cproj = np.zeros((nreg, ncls, ncls, 6), complex)  # projected impedance m of column set b
        self.wrhs = np.zeros((nreg, ncls, 4), complex)          # weights of <t,E>/ETA0, <t,H>, <nxt,E>/ETA0, <nxt,H>
        for r in range(nreg):
            for a, A in enumerate(self.sets):
                sa = [(s, t) for rr, s, t in A.sides if rr == r and s]
                if not sa:
                    continue
                ROWS[A.rows](self, r, a, A, sa[0])
        for c, A in enumerate(self.sets):                      # film: mean rows get the sheet jumps, Eq. (msheet)
            if A.ms is not None:
                ra, jm, mm = A.ms
                row = mm if A.kind == 'J' else jm              # n x (H_a - H_b) = J_s, (E_a - E_b)_t = n x M_s
                self.coef[ra, row, c, IK] -= 2*self.coef[:, row, c, IK].sum()
        self._built = True

    def _rows_field(self, r, a, A, sa):
        """Field rows of set a (side sa = (sigma, tau)) against the sets in region r: PMCHWT, EFIE, MFIE, CFIE;
        PS, CPS: J row in the plus region only (E, CPS: E and n x H), M row in the minus region only (H); a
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
        """Weight of the field row of set A in region r.  PS, CPS: 1 for the J row in the plus region and the
        M row in the minus region, else 0; a region in A.mix (_psmix): 1/2 for both.  Seam set: its weights
        roww.  Other rows: 1."""
        if A.roww is not None:
            return A.roww.get(r, 0.0)
        if A.face.ie in ('PS', 'CPS'):
            on = r in A.mix or r == (A.face.plus if A.kind == 'J' else A.face.minus)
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
        face = A.face
        if face.type == 'PEN' and not self._cps(A, r):
            return [sig, 0, 0, 0] if A.kind == 'J' else [0, sig, 0, 0]
        w1, w2 = self._weights(A, r)
        return [w1, 0, 0, -tau*w2] if A.kind == 'J' else [0, w1, tau*w2, 0]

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
        c2 = self.cproj if pro else self._cavg(nps)            # stripe coefficients: m fields, else mean fields
        cw, cs = (self._cavg(nps, True), self._cavg(nps)) if pro and nps else (None, None)
        sec = np.zeros(2)
        for r in range(len(self.k)):
            rows = np.zeros((len(self.k), 2), np.int32)
            if not (c2[r].any() or (cs is not None and (cw[r].any() or cs[r].any()))):
                rows[r, 1] = len(self.slots[r][0])                 # all rows of the region, no stripe
                sec += en.fill(Z, self.S, self.k, self.slots, self.coef, order, nthreads, rows=rows)
                continue
            if not pro:                                         # sheet mean fields: column stripes
                on = np.flatnonzero(c2[r].any(axis=(1, 2)))     # row sets with mean fields
                tri, cls, dof = self.slots[r]
                v = np.unique(np.abs(dof[np.isin(cls, on)]))
                v = v[v > 0] - 1                                # rows of the stripe
                rmap = np.full(self.N, -1, np.int32)
                rmap[v] = np.arange(len(v))
                rows[r, 1] = len(tri)
                cols = np.zeros_like(rows)
                for g0, g1, u in self._stripes(r, len(v)):
                    cols[r] = g0, g1
                    cmap = np.full(self.N, -1, np.int32)
                    cmap[u] = np.arange(len(u))
                    st = np.zeros((len(v), len(u)), complex, order='F')
                    sec += en.fill(Z, self.S, self.k, self.slots, np.concatenate([self.coef, c2], -1), order,
                                   nthreads, st, rows, rmap, cols, cmap)
                    for a in nps:
                        self._npsheet(Z, a, st, u, rmap)
                continue
            for g0, g1, u in self._stripes(r):
                rows[r] = g0, g1
                rmap = np.full(self.N, -1, np.int32)
                rmap[u] = np.arange(len(u))

                cf = [self.coef, c2] + ([cw, cs] if pro and nps else [])
                st = [np.zeros((len(u), self.N), complex, order='F') for _ in cf[1:]]
                sec += en.fill(Z, self.S, self.k, self.slots, np.concatenate(cf, -1), order, nthreads, st,
                               rows, rmap)                         # one pass: Z and every stripe
                if pro:                                            # Z_J += c Z_M G^-1 X
                    self._project(Z, st[0], u)
                if pro and nps:                                    # sheet mean fields with m projected
                    self._project(st[2], st[1])
                st = st[-1]
                for a in nps:
                    self._npsheet(Z, a, st, u)
        for a in nps:
            self._npsheet(Z, a)
        self.sec = tuple(sec)
        self._bcrows(Z)                                         # last: rim rows are Gram rows only
        self._npol(Z)
        return Z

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

    @staticmethod
    def _mat(R, K, V, shape):
        """Matrix of the triplets: sparse with scipy, else dense."""
        try:
            import scipy.sparse as sp
            return sp.csc_matrix((V, (R, K)), shape=shape)
        except ImportError:
            M = np.zeros(shape, complex)
            np.add.at(M, (R, K), V)
            return M

    @staticmethod
    def _solver(G):
        """V -> G^-1 V: sparse LU of a sparse G in the engine (threads), else dense."""
        if hasattr(G, 'tocsc'):
            return en.Gram(G).solve
        return lambda V: np.linalg.solve(G, V)

    def _gmat(self, A, C, q):
        """<f_A, T_q f_C> (q: 0 <f, f>, 1 <f, n x f>, 2 <div f, div f>) as a _mat, with its unknown rows and
        columns (cached per build)."""
        key = (id(A), id(C), q)
        if key not in self._gm:
            R, K, V, ca, cc = self._triplets(A, C, q)
            self._gm[key] = (self._mat(R, K, V, (len(ca), len(cc))), ca, cc)
        return self._gm[key]

    def _lu(self, A):
        """G^-1 of set A (_solver of <f, f>; cached per build)."""
        key = (id(A), 'lu')
        if key not in self._gm:
            self._gm[key] = self._solver(self._gmat(A, A, 0)[0])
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

    def _gram(self, B):
        """Sparse LU (en.Gram) of the RT Gram G = <f, f> and the mixed Gram X = <f, n x f> of set B (self pairs:
        identity terms of the kernel, one triangle at a time); cached per triangle set."""
        import scipy.sparse as sp
        key = (id(B.tri), id(B.dof))
        if key not in self._grams:
            Gt, Xt, _ = self._gram_tri(B.tri)
            d, s = B.dof, np.sign(B.dof)
            on = (d != 0)[:, :, None] & (d != 0)[:, None]
            sg, a = s[:, :, None]*s[:, None], np.abs(d) - 1
            rows, cols = np.broadcast_to(a[:, :, None], on.shape)[on], np.broadcast_to(a[:, None], on.shape)[on]
            G = sp.csc_matrix(((sg*Gt)[on], (rows, cols)), shape=(B.N, B.N))
            X = sp.csr_matrix(((sg*Xt)[on], (rows, cols)), shape=(B.N, B.N))
            self._grams[key] = (en.Gram(G), X)
        return self._grams[key]

    def _quad(self):
        """Gauss-Legendre rule (p + 8 points per axis) on the collapsed square: points u (nq, 2), weights."""
        s, w = np.polynomial.legendre.leggauss(self.p + 8)
        s, w = (s + 1)/2, w/2
        a, b = np.meshgrid(s, s, indexing='ij')
        return np.stack([a.ravel(), (b*(1 - a)).ravel()], 1), np.outer(w*(1 - s), w).ravel()

    def _gram_tri(self, tri):
        """<f_a, f_b>, <f_a, n x f_b>, <div f_a, div f_b> (len(tri), nbf, nbf) per triangle function.  Piola:
        f dS = J fh du, div f dS = divh fh du; Gauss-Legendre on the collapsed square (curved: exact up to the
        rational 1/|J|, 1e-14 here; flat: exact)."""
        u, wq = self._quad()
        if not self.curved:
            from rt import RT as FRT, physical
            val, jac = FRT(self.p).eval(u)
            V = self.S.x[tri].reshape(-1, 3, 3)
            f, div, _, n, D = physical(V, val, jac, self.nbf, self.p)
            W = wq[None]*D[:, None]
            nf = np.cross(n[:, None, None], f)
        else:
            from basis import RT as CRT
            _, yu, yv = _curved_frame(self.S.x[tri], u)
            nr = np.cross(yu, yv)
            jd = np.linalg.norm(nr, axis=2)
            val, dh = CRT(self.p).eval(u)                              # (nbf, nq, 2), (nbf, nq)
            f = val[None, ..., :1]*yu[:, None] + val[None, ..., 1:]*yv[:, None]   # f dS/du (nt, nbf, nq, 3)
            nf = np.cross((nr/jd[..., None])[:, None], f)
            W = wq[None]/jd
            div = np.broadcast_to(dh[None], (len(tri),) + dh.shape)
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
        map.  A point on a surface (in the plane of a piece and inside it, or w not an integer): ValueError."""
        if not self._built:
            self.build()
        X = self.S.x.reshape(self.S.nt, -1, 3)
        if self.curved:
            s = np.arange(n + 1)/n
            I, J = np.meshgrid(np.arange(n + 1), np.arange(n + 1), indexing='ij')
            ok = I + J <= n
            uv = np.stack([s[I[ok]], s[J[ok]]], 1)
            idx = -np.ones((n + 1, n + 1), int)
            idx[I[ok], J[ok]] = np.arange(ok.sum())
            sub = [(idx[i, j], idx[i + 1, j], idx[i, j + 1]) for i in range(n) for j in range(n - i)]
            sub += [(idx[i + 1, j], idx[i + 1, j + 1], idx[i, j + 1]) for i in range(n) for j in range(n - 1 - i)]
            from geometry import monomials
            cf = _curved_frame(self.S.x, uv[:1])[0]
            Y = np.einsum('qm,tmc->tqc', monomials(uv, 2), cf)
            X = Y[:, np.array(sub)].reshape(-1, 3, 3)
            rep = len(sub)
        else:
            X, rep = X[:, :3], 1
        pm = []                                                            # (plus, minus) per triangle
        for S, faces, lab in self.parts:
            fl = np.array([(F.plus, F.minus) for F in faces])
            pm.append(fl[np.zeros(S.nt, int) if lab is None else lab])
        pm = np.concatenate(pm)
        pm = np.repeat(pm, rep, axis=0)
        nreg = len(self.k)
        sgn = np.zeros((len(X), nreg))
        for r in range(nreg):
            sgn[:, r] = (pm[:, 1] == r).astype(float) - (pm[:, 0] == r)
        vol = np.einsum('tc,tc->t', X[:, 0], np.cross(X[:, 1], X[:, 2])) @ sgn/6
        pts = np.atleast_2d(np.asarray(pts, float))
        size = np.ptp(X.reshape(-1, 3), 0).max()
        w = np.zeros((len(pts), nreg))
        nc = max(1, en.STRIPE//(200*len(X)))
        for p0 in range(0, len(pts), nc):
            a = X[None] - pts[p0:p0 + nc, None, None]                     # (np, nt, 3, 3)
            la = np.linalg.norm(a, axis=3)
            num = np.einsum('ptc,ptc->pt', a[:, :, 0], np.cross(a[:, :, 1], a[:, :, 2]))
            den = (la[..., 0]*la[..., 1]*la[..., 2] + np.einsum('ptc,ptc->pt', a[:, :, 0], a[:, :, 1])*la[..., 2]
                   + np.einsum('ptc,ptc->pt', a[:, :, 1], a[:, :, 2])*la[..., 0]
                   + np.einsum('ptc,ptc->pt', a[:, :, 2], a[:, :, 0])*la[..., 1])
            on = ((np.abs(num) <= 1e-9*la.prod(-1)) & (den <= 0)) | (la.min(-1) <= 1e-9*size)   # in a piece, at a node
            if on.any():
                raise ValueError('region: a point on a surface')
            w[p0:p0 + nc] = 2*np.arctan2(num, den) @ sgn/(4*np.pi)
        if np.abs(w - np.round(w)).max(initial=0) > 1e-6:
            raise ValueError('region: a point on a surface')
        inside = np.round(w) == np.where(vol > 0, 1, 0)
        if (inside.sum(1) > 1).any():
            raise ValueError('region: regions overlap')
        return np.where(inside.any(1), inside.argmax(1), -1)

    def currents(self, x, r):
        """J, M per triangle function (n,) of the currents that radiate in region r, on its identity surface."""
        Sr, tri = self._sub(r)
        pos = {t: i for i, t in enumerate(tri)}
        J, M, mp = np.zeros(Sr.N, complex), np.zeros(Sr.N, complex), {}
        stri, scls, sdof = self.slots[r]
        for i, (t, c) in enumerate(zip(stri, scls)):
            st = self.sets[c]
            sig = [s for rr, s, _ in st.sides if rr == r][0]
            d = sdof[i]
            g, tw = self._twin(st, r)
            v = np.where(d != 0, np.sign(d)*x[np.abs(d) - 1], 0)*sig*g
            o = pos[t]*self.nbf
            if st.kind == 'J':
                J[o:o + self.nbf] += v
            else:
                M[o:o + self.nbf] += ETA0*v
            if tw and sig:
                if c not in mp:
                    mp[c] = self.mproj(x, st)
                w = sig*np.where(d != 0, np.sign(d)*mp[c][np.abs(d) - 1 - st.off], 0)
                if tw == 'J':
                    J[o:o + self.nbf] += w
                else:
                    M[o:o + self.nbf] += ETA0*w
        return Sr, J, M

    def far(self, x, rhat, r=0, order=0, nthreads=0, sources=()):
        """Far field F (nd, 3) in region r of the surface currents and the known currents of the sources (Gap line
        currents): E = F e^{ik r}/r.  Incident fields are not in F."""
        Sr, J, M = self.currents(x, r)
        F = en.far_field(Sr, self.k[r], self.eta[r], J, M, rhat, order, nthreads)
        rhat = np.asarray(rhat, float).reshape(-1, 3)
        for s in sources:
            F = s._add_far(self, r, rhat, F)
        return F

    def fields(self, x, pts, r, sources=(), order=0, nthreads=0):
        """E, H (np, 3) in region r at points off the surfaces: surface currents and the sources (incident
        fields of region r, Gap line currents)."""
        Sr, J, M = self.currents(x, r)
        E, H = en.fields(Sr, self.k[r], self.eta[r], J, M, pts, order, nthreads)
        pts = np.atleast_2d(pts)
        for s in sources:
            E, H = s._add_fields(self, r, pts, E, H)
        return E, H


ROWS = {'field': Model._rows_field, 'gram': Model._rows_gram, 'sheet': Model._rows_sheet}   # row kind -> rows


def directions(nth=24, nph=None):
    """Gauss-Legendre x uniform grid: unit vectors (P, 3), weights (P,) summing to 4 pi."""
    nph = nph or 2*nth
    x, w = np.polynomial.legendre.leggauss(nth)
    T, P = np.meshgrid(np.arccos(x), 2*np.pi*np.arange(nph)/nph, indexing='ij')
    W = np.repeat(w, nph)*2*np.pi/nph
    T, P = T.ravel(), P.ravel()
    return np.stack([np.sin(T)*np.cos(P), np.sin(T)*np.sin(P), np.cos(T)], 1), W
