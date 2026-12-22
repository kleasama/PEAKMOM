"""Delta-gap ports: Gap (interface), Feed (sheet), their right-hand sides, currents and network."""
import numpy as np

import engine as en
from engine import K, L, NK, NL
from faces import Face, _Set
from media import ETA0
from sources import Source


class Port(Source):
    """Delta-gap port: voltage V; current I = c . x (Model.current), input impedance V/I, Model.network."""
    V = 1.0

    def _c(self, m, r=None):
        raise NotImplementedError


class Gap(Port):
    """Delta-gap port on an interface (Model.add with labels): tangential E = V delta_c nu on the PEC faces at
    the cut c, a chain of mesh edges from vertex a to vertex b: the vertices on the straight line a b, or the
    vertices where on(P) is true (curved cut).  Flat or curved triangles, any p.  It enters as the known
    magnetic line current M = -n x E = V' t delta_c (t: unit tangent of the cut) with end charges
    V' (delta_a - delta_b), sides as a mean M; ng Gauss points per cut edge.  Its line current radiates in
    Model.far and Model.fields."""

    def __init__(self, a, b, nu, V=1.0, ng=12, on=None):
        self.a, self.b, self.nu, self.V, self.ng, self.on = (np.asarray(a, float), np.asarray(b, float),
                                                             np.asarray(nu, float), V, ng, on)

    def _add_rhs(self, m, b, order, nthreads):
        b += m._gap_rhs(self, order, nthreads)

    def _c(self, m, r=None):
        return -m._cut(self, r)

    def _add_far(self, m, r, rhat, F):
        m._bind(self)
        k = m.k[r]
        for rr, sg, _ in self.sides:
            if rr == r:
                Lm = sg*np.exp(-1j*k*rhat @ self.x.T) @ (self.w[:, None]*self.Mt)
                F = F - 1j*k/(4*np.pi)*np.cross(rhat, Lm)
        return F

    def _add_fields(self, m, r, pts, E, H):
        m._bind(self)
        k, eta = m.k[r], m.eta[r]
        for rr, sg, _ in self.sides:
            if rr == r:
                d, G, dG = _green(pts, self.x, k)
                de, _, dGe = _green(pts, np.stack([self.a, self.b]), k)
                q = sg*self.Vp*np.array([1, -1])                                    # end charges
                E = E - sg*np.einsum('pq,q,pqc->pc', dG, self.w, np.cross(d, self.Mt[None]))
                H = H + 1j*k/eta*sg*G @ (self.w[:, None]*self.Mt) + 1j/(k*eta)*np.einsum('pq,q,pqc->pc', dGe, q, de)
        return E, H


class Feed(Port):
    """Delta-gap port on a sheet (no interface): rows <f_n, E> = V v_n.  v_n = +-flux of the edge unknown n on the
    cut that joins a triangle of a to one of b (+: from a to b); I = v . x.  The cut: the edges whose two
    vertices are on (vertex mask of each part, or a function of its points P).  a, b: triangle masks over the
    model triangles (parts in order), or functions of the triangle centroids (nt, 3)."""

    def __init__(self, on, a, b, V=1.0):
        self.on, self.a, self.b, self.V = on, a, b, V

    def _v(self, m):
        if getattr(self, 'model', None) is not m:
            if not m._built:
                m.build()
            cen = m.S.x[:, :9].reshape(-1, 3, 3).mean(1)
            A, B = (np.asarray(s(cen) if callable(s) else s, bool) for s in (self.a, self.b))
            on = [np.asarray(self.on(S.P) if callable(self.on) else self.on, bool) for S, _, _ in m.parts]
            v = np.zeros(m.N)
            for st in m.sets:
                if st.kind == 'J' and len(st.edge):            # J only (impedance faces carry RT M too)
                    u, w, tp, tm = st.edge.T
                    o = on[np.searchsorted(m.t0, tp[0], 'right') - 1]
                    hit = np.flatnonzero(o[u] & o[w] & ((A[tp] & B[tm]) | (B[tp] & A[tm])))
                    v[st.off + hit] = np.where(A[tp[hit]], 1.0, -1.0)*st.flux[hit]
            if not v.any():
                raise ValueError('feed: no edge unknown joins a to b on the cut')
            self.vec, self.model = v, m
        return self.vec

    def _add_rhs(self, m, b, order, nthreads):
        b += self.V*self._v(m)/ETA0

    def _c(self, m, r=None):
        return self._v(m)


def _green(pts, y, k):
    """d = pts - y (np, ny, 3), G, G'/R (grad G = d G'/R)."""
    d = pts[:, None] - y[None]
    R = np.linalg.norm(d, axis=2)
    G = np.exp(1j*k*R)/(4*np.pi*R)
    return d, G, G*(1j*k - 1/R)/R


def _self_pot(x, p, k, u0, n=16):
    """A (nbf, 3, m), Phi (nbf, m), C = curl A (nbf, 3, m) of the RT(p) functions of the curved triangle with
    nodes x (18,) at its own points y(u0), u0 (m, 2) on the closure: Piola (f dS = J fh du, div f dS = divh
    du), Duffy rules on the sub-triangles at u0 (sinh rule along the far edge).  The curved point entry is
    not finite there."""
    from basis import RT as CRT
    from geometry import NODES6, monomials
    c = np.linalg.solve(monomials(NODES6, 2), x.reshape(6, 3))
    ref = np.array([[0., 0], [1, 0], [0, 1]])
    s, w = np.polynomial.legendre.leggauss(n)
    s, w = (s + 1)/2, w/2
    rt = CRT(p)
    A, Phi, C = (np.zeros((rt.nbf, 3, len(u0)), complex), np.zeros((rt.nbf, len(u0)), complex),
                 np.zeros((rt.nbf, 3, len(u0)), complex))
    for i, v in enumerate(u0):
        xo = monomials(v, 2) @ c
        for l in range(3):
            r1, r2 = ref[l], ref[(l + 1) % 3]
            e = r2 - r1
            L2 = e @ e
            h = abs((r1 - v)[0]*e[1] - (r1 - v)[1]*e[0])/np.sqrt(L2)      # distance to the far edge
            if h < 1e-12:
                continue
            e0 = (v - r1) @ e/L2                                           # foot on the far edge
            a0, a1 = np.arcsinh(-e0*np.sqrt(L2)/h), np.arcsinh((1 - e0)*np.sqrt(L2)/h)
            mu = a0 + (a1 - a0)*s                                          # sinh rule along the edge
            eta = e0 + h/np.sqrt(L2)*np.sinh(mu)
            deta = (a1 - a0)*w*h/np.sqrt(L2)*np.cosh(mu)
            q = r1 + np.outer(eta, e)
            u = (v + s[None, :, None]*(q - v)[:, None]).reshape(-1, 2)         # Duffy at v
            ww = (np.outer(deta, w*s)*h*np.sqrt(L2)).ravel()
            y = monomials(u, 2) @ c
            J1 = c[1] + 2*np.outer(u[:, 0], c[3]) + np.outer(u[:, 1], c[4])
            J2 = c[2] + np.outer(u[:, 0], c[4]) + 2*np.outer(u[:, 1], c[5])
            d = xo - y
            R = np.linalg.norm(d, axis=1)
            G = np.exp(1j*k*R)/(4*np.pi*R)*ww
            dG = G*(1j*k - 1/R)/R                              # grad_x G = d dG
            val, div = rt.eval(u)
            f = val[..., :1]*J1 + val[..., 1:]*J2               # (nbf, nq, 3)
            A[:, :, i] += np.einsum('q,aqc->ac', G, f)
            Phi[:, i] += div @ G
            C[:, :, i] += np.einsum('q,qc,aqc->ac', dG, d[:, [1, 2, 0]], f[..., [2, 0, 1]]) - \
                np.einsum('q,qc,aqc->ac', dG, d[:, [2, 0, 1]], f[..., [1, 2, 0]])
    return A, Phi, C


def sparams(Y, z0=50.0):
    """Scattering matrix of admittance matrix Y for reference impedance z0 (ohm)."""
    E = np.eye(len(Y))
    return np.linalg.solve(E + z0*Y, E - z0*Y)


class Ports:
    """Port part of Model."""

    def _bind(self, g):
        """Cut of gap g: Gauss points x, weights w, line current Mt (nq, 3) = V' t, V', sides; cut[set] =
        (unknowns, flux along nu)."""
        if getattr(g, 'model', None) is self:
            return
        if not self._built:
            self.build()
        f, S, faces, on, hit, t = self._cut_part(g)
        g.sides = faces[0].both
        x, tan, nrm, cut, wg = self._cut_points(g, f, S, on, hit, t)
        dl = np.linalg.norm(tan, axis=1)
        tan = tan/dl[:, None]
        g.x, g.w = x, dl*np.tile(wg/2, len(cut))
        g.Vp = -g.V*np.sign(np.cross(nrm[0], g.nu) @ tan[0])
        g.Mt = g.Vp*tan
        cen = S.P[S.T].mean(1)
        g.cut = {}
        for c, st in enumerate(self.sets):
            m = np.array([(u, v) in cut for u, v in st.edge[:, :2]], bool) if len(st.edge) else np.zeros(0, bool)
            if m.any():
                tp, tm = st.edge[m, 2] - self.t0[f], st.edge[m, 3] - self.t0[f]
                g.cut[c] = (np.flatnonzero(m), np.sign((cen[tm] - cen[tp]) @ g.nu)*st.flux[m])
        g.model = self

    def _cut_part(self, g):
        """Part with the cut of gap g: its index, surface, faces, vertex mask of the cut, cut triangles, unit
        vector a -> b."""
        t = g.b - g.a
        ln = np.linalg.norm(t)
        t = t/ln
        for f, (S, faces, label) in enumerate(self.parts):
            if g.on is None:
                d = S.P - g.a
                s = d @ t
                on = (np.linalg.norm(d - s[:, None]*t, axis=1) < 1e-9*ln) & (s > -1e-9*ln) & (s < ln*(1 + 1e-9))
            else:
                on = np.asarray(g.on(S.P), bool)
            hit = on[S.T].sum(1) == 2
            if label is not None and hit.any():
                break
        else:
            raise ValueError('gap: no interface mesh line from a to b')
        if not all(faces[i].type in ('PEC', 'GIBC') for i in label[hit]):
            raise ValueError('gap on metal faces')
        return f, S, faces, on, hit, t

    def _cut_points(self, g, f, S, on, hit, t):
        """Gauss points x, tangents and normals of the cut edges of part f; cut {edge: number}; rule
        weights; sets g.own (cut points per triangle)."""
        xg, wg = np.polynomial.legendre.leggauss(g.ng)
        r = (1 + xg)/2                                         # edge parameter, u -> v
        ref = np.array([[0., 0], [1, 0], [0, 1]])
        cut, x, tan, nrm, g.own = {}, [], [], [], {}           # own: cut points per triangle (cols, u0)

        def own(tt, cols, u0):
            c0, v0 = g.own.get(self.t0[f] + tt, (np.zeros(0, int), np.zeros((0, 2))))
            g.own[self.t0[f] + tt] = (np.concatenate([c0, cols]), np.concatenate([v0, u0]))
        for ti in np.flatnonzero(hit):
            tri = S.T[ti]
            u, v = (int(q) for q in tri[on[tri]])
            if (S.P[v] - S.P[u]) @ t < 0:
                u, v = v, u
            if (min(u, v), max(u, v)) in cut:
                continue
            e = cut[(min(u, v), max(u, v))] = len(cut)
            for tt in np.flatnonzero((S.T == u).any(1) & (S.T == v).any(1)):
                ru, rv = ref[list(S.T[tt]).index(u)], ref[list(S.T[tt]).index(v)]
                own(tt, np.arange(e*g.ng, (e + 1)*g.ng), ru + np.outer(r, rv - ru))
            if S.curved:
                ru, rv = ref[list(tri).index(u)], ref[list(tri).index(v)]
                uv = ru + np.outer(r, rv - ru)
                ts = np.full(g.ng, ti)
                x.append(S.mesh.y(np.array([ti]), uv)[0])
                J1, J2 = S.mesh.tangents(ts, uv)
                tan.append(J1*(rv - ru)[0] + J2*(rv - ru)[1])
                nrm.append(S.mesh.normal(ts, uv))
            else:
                x.append(S.P[u] + np.outer(r, S.P[v] - S.P[u]))
                tan.append(np.tile(S.P[v] - S.P[u], (g.ng, 1)))
                nrm.append(np.tile(S.n[ti], (g.ng, 1)))
        for j, end in enumerate((g.a, g.b) if S.curved else ()):
            iv = int(np.argmin(np.linalg.norm(S.P - end, axis=1)))
            for tt in np.flatnonzero((S.T == iv).any(1)):
                own(tt, np.array([len(cut)*g.ng + j]), ref[[list(S.T[tt]).index(iv)]])
        return np.concatenate(x), np.concatenate(tan), np.concatenate(nrm), cut, wg

    def _gap_rhs(self, g, order, nthreads):
        """Minus the rows of the gap line current: operator part at the cut points and ends (reciprocity), and
        half the gap field on each side (identity) on the unknowns that cross the cut."""
        if not all(st.nps is None for st in self.sets):
            raise ValueError('gap with a closed Stack sheet (Eq. npsheet) in the model')
        self._bind(g)
        b = np.zeros(self.N, complex)
        G = _Set('M', Face('PEN', g.sides[0][0], g.sides[1][0]), g.sides, None, None, 0, None, None)
        ng = len(g.w)
        Vp = g.Vp
        for r, sg, _ in g.sides:
            Sr, tri = self._sub(r)
            k = self.k[r]
            q = en.point(Sr, k, np.vstack([g.x, g.a, g.b]), order, nthreads)
            loc = {int(t): i for i, t in enumerate(tri)}
            for t, (cols, u0) in g.own.items():                # own points: principal values
                if t not in loc:
                    continue
                rows = slice(loc[t]*self.nbf, (loc[t] + 1)*self.nbf)
                if self.curved:                                # the curved entry is not finite there
                    A, Phi, C = _self_pot(Sr.x[loc[t]], self.p, k, u0)
                    q['A'][rows][:, :, cols], q['Phi'][rows][:, cols], q['C'][rows][:, :, cols] = A, Phi, C
                else:                                          # flat: curl A is normal; no side limit
                    X = Sr.x[loc[t]].reshape(3, 3)
                    n = np.cross(X[1] - X[0], X[2] - X[0])
                    n = n/np.linalg.norm(n)
                    C = q['C'][rows][:, :, cols]
                    q['C'][rows][:, :, cols] = np.einsum('fcq,c,d->fdq', C, n, n)
            Kf = np.einsum('ncp,p,pc->n', q['C'][:, :, :ng], g.w, g.Mt)/ETA0
            Lf = (-1j*k*np.einsum('ncp,p,pc->n', q['A'][:, :, :ng], g.w, g.Mt)
                  + 1j/k*Vp*(q['Phi'][:, ng] - q['Phi'][:, ng + 1]))/ETA0
            pos = np.full(self.S.nt, -1)
            pos[tri] = np.arange(len(tri))
            stri, scls, sdof = self.slots[r]
            cf = np.array([self._gap_coef(A, G, r, sg) for A in self.sets])
            if cf[:, [NL, NK]].any():
                raise ValueError('gap with n x rows')
            fv = (pos[stri][:, None]*self.nbf + np.arange(self.nbf))
            v = cf[scls, L][:, None]*Lf[fv] + cf[scls, K][:, None]*Kf[fv]
            en.scatter(b, sdof, -v)
            for c, (idx, fl) in g.cut.items():
                A = self.sets[c]
                for rr, sa, ta in A.sides:
                    if rr == r:
                        b[A.off + idx] -= 0.5*ta*cf[c, K]*g.V*fl/ETA0
        self._bcrows(b=b)
        return b

    def _gap_coef(self, A, G, r, sg):
        """Coefficients of row set A in region r against the line current G (sigma sg there)."""
        if not A.side(r) or A.bc is not None or not self._roww(A, r):
            return np.zeros(6)
        if A.zsh is not None:
            return self._scol(A, r, sg, False) if A.ms is None or r == A.ms[0] else np.zeros(6)
        sig, tau = A.side(r)
        return self._roww(A, r)*self._pair(A, G, r, sig*sg, tau, False)

    def _cut(self, g, r=None):
        """Vector v (N,): current through the cut of gap g along nu is v . x (all sides, or those in region r)."""
        self._bind(g)
        v = np.zeros(self.N, complex)
        for c, (idx, fl) in g.cut.items():
            st = self.sets[c]
            if st.kind == 'J':
                v[st.off + idx] += sum(s for rr, s, _ in st.sides if r is None or rr == r)*fl
        return v

    def port(self, g, order=0, nthreads=0):
        """Port g (Gap or Feed) as (b, c): Z x = V b, port current I = c . x, admittance I/V."""
        if not isinstance(g, Port):
            raise TypeError('port: Gap or Feed, not %s' % type(g).__name__)
        b = self.rhs([g], order, nthreads)
        return b/g.V, g._c(self)

    def network(self, ports, Z=None, loads=None, order=0, nthreads=0):
        """Admittance matrix Y (P, P), Y[q, p] = I_q for 1 V at port p and 0 V at the others.  loads[q] (ohm or
        None): lumped impedance Z_L in series with port q, Y_L = (E + Y Z_L)^-1 Y.  Z (default: fill) is
        factored in place and lost: peak memory Z."""
        Z = self.fill(order, nthreads) if Z is None else Z
        bc = [self.port(g, order, nthreads) for g in ports]
        B, C = np.stack([b for b, _ in bc], 1), np.stack([c for _, c in bc])
        Y = C @ en.solve(Z, B)
        if loads is not None and any(loads):
            zl = np.diag([complex(z) if z else 0 for z in loads])
            Y = np.linalg.solve(np.eye(len(Y)) + Y @ zl, Y)
        return Y

    def current(self, x, g, r=None):
        """Port current I = V/Z_in of port g (Gap: total, or of the currents of region r)."""
        return g._c(self, r) @ x
