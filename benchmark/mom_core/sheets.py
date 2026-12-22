"""Impedance faces (GIBC): laws, coefficient rows, Gram rows, projected m, normal polarisation."""
import numpy as np

import engine as en
from engine import IK, INK, K, L, NK, NL
from geometry import _curved_frame
from media import ETA0, Stack

CSHEET = 1.0          # selection: mean + sheet form if c >= CSHEET (Eq. pairs), else the shielding form


def _dense(M):
    return M.toarray() if hasattr(M, 'toarray') else M


def _span(i):
    """Slice of the sorted indices i if they are consecutive (a view of Z, no gather), else i."""
    return slice(int(i[0]), int(i[-1]) + 1) if len(i) and i[-1] - i[0] == len(i) - 1 else i


def _add(Z, r, c, M):
    """Z[rows r, columns c] += M; r, c sorted indices (slices where consecutive)."""
    r, c = _span(r), _span(c)
    if isinstance(r, slice) or isinstance(c, slice):
        Z[r, c] += M
    else:
        Z[np.ix_(r, c)] += M


def _sheetform(Z):
    """True if a GIBC film (Z/ETA0) takes the mean + sheet form (Eq. msheet): c = max(|z_e|, |z_o|) >= CSHEET,
    z_e = (Z11 + Z12 + Z21 + Z22)/4 (mean E per J_s), z_o = Z11 + Z22 - Z12 - Z21 (E jump per mean J).  Small c
    (metal, thin shields): the shielding form, side M by the local map (Eq. ifimp); Z -> 0 is the PEC face (a check only)."""
    ze, zo = Z.sum()/4, Z[0, 0] + Z[1, 1] - Z[0, 1] - Z[1, 0]
    return max(abs(ze), abs(zo)) >= CSHEET


def _closed(T):
    """True if each edge of the triangles T (corner ids) has two of them: no rim."""
    e = np.sort(T[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), 1)
    return bool((np.unique(e, axis=0, return_counts=True)[1] == 2).all())


def _gstc(z):
    """Open GIBC sheet rows (z = Z/ETA0, symmetric): (two currents?, (w, cs, cx) of the J row, of the M row),
    Eq. (gstc), each over its largest coefficient.  z = c ones (resistive sheet): one J, E_a = c J."""
    n = np.abs(z).max() or 1.0
    d = (z[0, 0] - 2*z[0, 1] + z[1, 1])/n
    jr = (d, (z[0, 0]*z[1, 1] - z[0, 1]**2)/n, (z[0, 0] - z[0, 1])/n)
    if max(map(abs, jr)) <= 1e-12:
        return False, (1.0, z[0, 1], 0.0), None
    s = max(map(abs, jr))
    mr = (d, 1/n, (z[0, 1] - z[1, 1])/n)
    t = max(map(abs, mr))
    return True, tuple(v/s for v in jr), tuple(v/t for v in mr)


class Sheets:
    """Impedance part of Model."""

    def _zmat(self, face, deembed=True):
        """GIBC Z/ETA0 of a face.  A Stack face is de-embedded by its side-b region (Stack.abcd: mesh on the
        side-a surface); metal in an interface is not (foil on the PEN surface); Stack.deembed overrides."""
        z = face.law
        if face.opaque:                                        # each side sees Zs
            return self._zs(face)*np.eye(2)
        if isinstance(z, Stack):
            deembed = deembed if z.deembed is None else z.deembed
            Z = z.z(self.k0, self.media[face.minus] if deembed else None)/ETA0
        else:
            Z = np.asarray(z, complex)*np.ones((2, 2))/ETA0
        if not np.allclose(Z, Z.T, rtol=1e-12, atol=0):
            raise ValueError('GIBC Z must be symmetric (reciprocal)')
        return Z

    def _zs(self, face):
        """Zs/ETA0 of an opaque law."""
        z = face.law
        return (z.zs(self.k0) if isinstance(z, Stack) else complex(z))/ETA0

    def _gamma(self, face):
        """Gamma of a two-port law for J and m = M/ETA0: [[A, B/ETA0], [C ETA0, D]] = [[z11, det z], [1, z22]]/z12.
        Stack: its ABCD (de-embedded as _zmat), finite at Z12 -> infinity (no film: identity)."""
        z = face.law
        if isinstance(z, Stack):
            G = z.abcd(self.k0, self.media[face.minus] if z.deembed is not False else None)
            return G*np.array([[1, 1/ETA0], [ETA0, 1]])
        z = self._zmat(face)
        return np.array([[z[0, 0], np.linalg.det(z)], [1, z[1, 1]]])/z[0, 1]

    def _impedance(self, face, n0):
        """Current sets (kind, sides), maps m = sum c n x J_j and sheet Zsh/ETA0 of a GIBC face; set indices
        from n0.  A side of a two-port set in the other region has sigma 0 (columns only)."""
        if face.place == 'side':
            zs = self._zs(face)
            r, tau = (face.plus, 1) if face.plus >= 0 else (face.minus, -1)
            return [('J', [(r, 1, tau)])], [((n0, -tau*zs),)], None
        Z = self._zmat(face)
        a, b = face.plus, face.minus
        if a == b:                                             # open sheet: total J and M, Eq. (gstc)
            return [('J', [(a, 1, 1)])] + ([('M', [(a, 1, 1)])] if _gstc(Z)[0] else []), [()], Z
        return ([('J', [(a, 1, 1), (b, 0, 1)]), ('J', [(b, 1, -1), (a, 0, -1)])],
                [((n0, -Z[0, 0]), (n0 + 1, -Z[0, 1])), ((n0, Z[1, 0]), (n0 + 1, Z[1, 1]))], None)

    def _twin(self, B, r):
        """Column set B in region r: scale of its current, kind of its projected twin (None: no twin)."""
        if B.ps is None:
            return 1, 'M' if B.zmap else None
        return (B.ps[1], 'MJ'[B.kind == 'M']) if r == B.ps[0] else (1, None)

    def _rows_gram(self, r, a, A, sa):
        """Rows of an impedance M set: <t, M> - sum c <t, n x J_j>."""
        self.coef[r, a, a, INK] = 1.0
        for j, cj in A.bc:
            self.coef[r, a, j, IK] -= cj

    def _rows_sheet(self, r, a, A, sa=None):
        """Row a of a GIBC sheet, open or film (set J, then set M; side a limits; z = Z/ETA0, Eq. (gstc)):
        J row  D E_a = det(z) J + (z11 - z12) n x M   (E_a = z12 J if z = c ones),
        M row  D H_a = M + (z12 - z22) n x J,  D = z11 - z12 - z21 + z22; rows over max |coefficient|."""
        if A.ms is not None and r != A.ms[0]:                  # film: rows on side a only
            return
        z, j = A.zsh, a if A.kind == 'J' else a - 1
        g = _gstc(z)
        two, (w, cs, cx) = g[0], g[1 if A.kind == 'J' else 2]
        self.wrhs[r, a] = [w, 0, 0, 0] if A.kind == 'J' else [0, w, 0, 0]
        for b, B in enumerate(self.sets):
            sb = B.sigma(r)
            if not sb:
                continue
            g, tw = self._twin(B, r)
            self.coef[r, a, b] = g*self._scol(A, r, sb, B.kind == 'J')
            if tw:                                             # projected twin (m of a CFIE/MFIE face; PS film)
                self.cproj[r, a, b] = self._scol(A, r, sb, tw == 'J')
        if A.kind == 'J':
            self.coef[r, a, j, INK] += cs                      # <t, J>
            if two:
                self.coef[r, a, j + 1, IK] += cx               # <t, n x M>
        else:
            self.coef[r, a, a, INK] += cs                      # <t, M>
            self.coef[r, a, j, IK] += cx                       # <t, n x J>

    def _scol(self, A, r, s, bJ):
        """Coefficients (L, nL, K, nK, i4K, i4nK) of sheet row set A (side a, region r) against a J (bJ) or M
        source of sign s: E_a = eta L J + K M, H_a = -K J + L M/eta, times the row weight of _gstc."""
        c, e = np.zeros(6, complex), self.eta[r]/ETA0
        w = _gstc(A.zsh)[1 if A.kind == 'J' else 2][0]
        if A.kind == 'J':
            c[L], c[K] = w*s*(e if bJ else 0), w*s*(0 if bJ else 1)
        else:
            c[K], c[L] = w*s*(-1 if bJ else 0), w*s*(0 if bJ else 1/e)
        c[IK] = -0.5*c[K]
        return c

    def _bcrows(self, Z=None, b=None):
        """Rows of the rim functions of impedance M sets: their impedance rows only (Gram terms; the PEN half
        of the function is not tested).  Z rows set, or b rows zeroed."""
        rows = sorted({self.nset + n for st in self.sets if st.bc is not None for _, _, n, _ in st.jdof})
        if b is not None:
            b[rows] = 0
            return
        if not rows:
            return
        Z[rows] = 0
        for A in self.sets:
            if A.bc is None:
                continue
            for C, w, q in [(A, 1.0, 0)] + [(self.sets[j], -cj, 1) for j, cj in A.bc]:
                R, K, V, ca, cc = self._triplets(A, C, q)
                on = ca[R] >= self.nset
                np.add.at(Z, (ca[R[on]], cc[K[on]]), w*V[on])

    def _project(self, Z, Zm, u=None):
        """Z[u] += c Z_M G^-1 X over the sets with a projected m (CFIE, MFIE impedance faces, Eq. ibcP); Z_M:
        row stripe of the rows u of Z (None: Z is a stripe of the same rows)."""
        for B in self.sets:
            if B.proj:
                lu, X = self._gram(B)
                lu.project(X, Zm, B.off, Z, [(self.sets[j].off, cj) for j, cj in B.zmap], u)

    def mproj(self, x, B):
        """Projected twin of set B (N,): sum c G^-1 X x_j (m of an impedance J set; PS film: m of J, J of m)."""
        lu, X = self._gram(B)
        return lu.solve(sum(cj*(X @ x[self.sets[j].off:self.sets[j].off + B.N]) for j, cj in B.zmap))

    def _npol(self, Z):
        """Normal-polarisation terms of impedance M rows, Eq. (npol): -c X G^-1 D x_j/(i k0) per (j, c) in npe
        (n x grad by RT projection), c D x_j/(i k0) per (j, c) in npm; D = <div t, div f>; column blocks of at
        most STRIPE bytes."""
        for A in self.sets:
            if not (A.npe or A.npm):
                continue
            if A.npe:
                X, solve = self._gmat(A, A, 1)[0], self._lu(A)
            for j, c in A.npe:
                Dm, ca, cc = self._gmat(A, self.sets[j], 2)
                nb = max(1, en.STRIPE//(16*len(ca)))
                for c0 in range(0, len(cc), nb):
                    P = X @ solve(_dense(Dm[:, c0:c0 + nb]))
                    P *= -(c/(1j*self.k0))                     # in place: no temporaries of the stripe
                    _add(Z, ca, cc[c0:c0 + nb], P)
            for j, c in A.npm:                                  # sparse: nonzeros only
                Dm, ca, cc = self._gmat(A, self.sets[j], 2)
                D = Dm.tocoo() if hasattr(Dm, 'tocoo') else None
                if D is None:
                    _add(Z, ca, cc, c/(1j*self.k0)*Dm)
                else:
                    Z[ca[D.row], cc[D.col]] += c/(1j*self.k0)*D.data

    def _cavg(self, nps, proj=False):
        """Z_M coefficients of the sheets nps: J row <n x t, H>, M row <n x t, E>/ETA0, mean of the two sides
        (no jump term), sources of all sets in the region (film, _film: both regions, mean = sum of the
        principal values); proj: the coefficients of the projected m of CFIE/MFIE sets (as M sources)."""
        c = np.zeros_like(self.cproj)
        for a, r in [(a, r) for a in nps for r, _, _ in self.sets[a].sides]:
            e = self.eta[r]/ETA0
            for b, B in enumerate(self.sets):
                sb = B.sigma(r)
                if not sb or proj and not B.proj:
                    continue
                if not proj and B.kind == 'J':
                    c[r, a, b, NK], c[r, a + 1, b, NL] = sb, sb*e
                else:                                           # M source, or projected m
                    c[r, a, b, NL], c[r, a + 1, b, NK] = -sb/e, sb
        return c

    def _npops(self, a):
        """Sheet J set a (M set a + 1): rows ia, ib; G^-1 (solve), X, D (_mat); row weights w; mean and half
        difference of alpha, beta (cached)."""
        A, B = self.sets[a], self.sets[a + 1]
        if A.ops is None:
            (X, ia, _), (D, _, _) = (self._gmat(A, A, q) for q in (1, 2))
            ib = self._space(B)[0]
            assert np.array_equal(ib - B.off, ia - A.off)
            z, (e, h) = A.zsh, A.nps
            n, d, det = np.abs(z).max(), z[0, 0] - 2*z[0, 1] + z[1, 1], z[0, 0]*z[1, 1] - z[0, 1]**2
            s = max(abs(d), abs(det), abs(z[0, 0] - z[0, 1]))/n                 # row scales of _gstc
            t = max(abs(d), 1, abs(z[0, 1] - z[1, 1]))/n
            ik, za, zb = 1j*self.k0*n, z[0, 0] - z[0, 1], z[1, 1] - z[0, 1]
            c = ((zb*e[0] - za*e[1])/(-ik*s), det*(h[0] + h[1])/(ik*s),         # J row: delta E, n x delta H
                 (e[0] + e[1])/(-ik*t), (za*h[0] - zb*h[1])/(-ik*t))            # M row: n x delta E, delta H
            A.ops = (ia, ib, self._lu(A), X, D, [((v[0] + v[1])/2, (v[0] - v[1])/2) for v in c])
        return A.ops

    def _npsheet(self, Z, a, st=None, u=None, rmap=None):
        """Normal-polarisation rows of a closed Stack sheet in the open form (J set a, M set a + 1; rows of
        _rows_sheet), Eq. (npsheet).  Side currents from the mean scattered fields (rows <n x t, H>,
        -<n x t, E>): Delta = J1 - J2 = 2 n x H, Sigma = m1 - m2 = -2 n x E/ETA0 by RT projection G^-1;
        per weight pair (mean, half difference) of _npops: De = D (mean j + dif Delta), Dm = D (mean m + dif Sigma);
        J row + De + X G^-1 Dm, M row + X G^-1 De + Dm.  st: stripe of the mean fields: the Delta, Sigma terms;
        None: the j, m terms (once).  Column stripe (rmap: row of st of each unknown; u: its columns of Z): G^-1
        acts on the columns, sparse.  Row stripe (rows u of Z): the columns of D G^-1 of these rows, dense.
        Column blocks of at most STRIPE bytes."""
        ia, ib, solve, X, D, (jj, jm, mj, mm) = self._npops(a)         # (mean, half difference) weights
        nb = max(1, en.STRIPE//(16*len(ia)))
        if st is None:
            for c0 in range(0, len(ia), nb):
                c = slice(c0, c0 + nb)
                Dc = _dense(D[:, c])
                XD = X @ solve(Dc)
                Z[np.ix_(ia, ia[c])] += jj[0]*Dc
                Z[np.ix_(ia, ib[c])] += jm[0]*XD
                Z[np.ix_(ib, ia[c])] += mj[0]*XD
                Z[np.ix_(ib, ib[c])] += mm[0]*Dc
            return
        for rows, (wd, wx), (rd, rx) in ((ia, (jj[1], mj[1]), (ia, ib)), (ib, (mm[1], jm[1]), (ib, ia))):
            if rmap is not None:
                M = -2*(D @ solve(st[rmap[rows]]))             # D Delta (D Sigma) of the stripe columns
                _add(Z, rd, u, wd*M)
                _add(Z, rx, u, wx*(X @ solve(M)))
                continue
            k = np.flatnonzero(np.isin(u, rows))               # stripe rows of this set: unit columns E
            if not len(k):
                continue
            E = np.zeros((len(rows), len(k)), complex)
            E[np.searchsorted(rows, u[k]), np.arange(len(k))] = 1
            M = -2*(D @ solve(E))                              # D Delta (D Sigma) per stripe row
            r = np.r_[rd, rx]
            o = np.argsort(r)
            P, r = np.vstack([wd*M, wx*(X @ solve(M))])[o], _span(r[o])
            nb = min(self.N, max(1, en.STRIPE//(16*len(P))))
            buf = np.empty((len(P), nb), complex, order='F')
            for c0 in range(0, self.N, nb):
                c1 = min(c0 + nb, self.N)
                np.matmul(P, st[k, c0:c1], out=buf[:, :c1 - c0])
                Z[r, c0:c1] += buf[:, :c1 - c0]

    def _nprhs(self, a, h):
        """Right-hand side parts (J rows, M rows) of _npsheet: h = (<div t, div Delta_i>, <div t, div Sigma_i>)
        of the incident field (exact, _divn)."""
        _, _, solve, X, _, (jj, jm, mj, mm) = self._npops(a)
        De, Dm = h[0][:, None], h[1][:, None]
        return (jj[1]*De + jm[1]*(X @ solve(Dm)))[:, 0], (mj[1]*(X @ solve(De)) + mm[1]*Dm)[:, 0]

    def _divn(self, A, src, r):
        """<div f, n.E/ETA0>, <div f, n.H> (2, N_A) of source src in region r over the functions of set A
        (quadrature of _gram_tri)."""
        (u, wq), tri = self._quad(), A.tri
        if not self.curved:
            from rt import RT as FRT, physical
            val, jac = FRT(self.p).eval(u)
            V = self.S.x[tri].reshape(-1, 3, 3)
            _, div, _, n, D = physical(V, val, jac, self.nbf, self.p)
            x = V[:, None, 0] + np.einsum('qi,tic->tqc', u, V[:, 1:] - V[:, None, 0])
            n, W = np.broadcast_to(n[:, None], x.shape), wq[None]*D[:, None]
        else:
            from basis import RT as CRT
            from geometry import monomials
            c, yu, yv = _curved_frame(self.S.x[tri], u)
            x = np.einsum('qm,tmc->tqc', monomials(u, 2), c)
            nr = np.cross(yu, yv)
            n = nr/np.linalg.norm(nr, axis=2)[..., None]
            div = np.broadcast_to(CRT(self.p).eval(u)[1][None], (len(tri), self.nbf, len(u)))
            W = np.broadcast_to(wq[None], (len(tri), len(u)))
        E, H = src.field(self.k[r], self.eta[r], x.reshape(-1, 3))
        en = np.stack([np.einsum('tqc,tqc->tq', n, F.reshape(x.shape)) for F in (E/ETA0, H)])
        loc = np.einsum('tq,taq,ktq->kta', W, div, en)
        out = np.zeros((2, self.N), complex)
        d = A.dof.ravel()
        on = d != 0
        for k in range(2):
            np.add.at(out[k], A.off + np.abs(d[on]) - 1, np.sign(d[on])*loc[k].reshape(-1)[on])
        return out[:, self._space(A)[0]]
