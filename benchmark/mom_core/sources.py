"""Excitations: incident fields (PlaneWave, Dipole, Field), ports (Gap, Feed), right-hand sides, network."""
import numpy as np

import engine as en
from engine import K, L, NK, NL
from faces import Face, _Set
from geometry import _curved_frame
from media import ETA0


def frame(theta, phi, pol):
    """Direction d and polarisation e (angle pol from theta-hat) of a plane wave; angles in deg."""
    t, f, a = np.radians([theta, phi, pol])
    d = np.array([np.sin(t)*np.cos(f), np.sin(t)*np.sin(f), np.cos(t)])
    th = np.array([np.cos(t)*np.cos(f), np.cos(t)*np.sin(f), -np.sin(t)])
    ph = np.array([-np.sin(f), np.cos(f), 0.0])
    return d, np.cos(a)*th + np.sin(a)*ph


class Source:
    """Excitation protocol.  Model.rhs, far, fields and network take one list of sources and call:
    _add_rhs(m, b, order, nthreads) (b += rows of the source), _add_fields(m, r, pts, E, H) (field of the source
    in region r, for the total field) and _add_far(m, r, rhat, F) (far field of its known currents)."""

    def _add_rhs(self, m, b, order, nthreads):
        raise NotImplementedError

    def _add_fields(self, m, r, pts, E, H):
        return E, H

    def _add_far(self, m, r, rhat, F):
        return F


class Incident(Source):
    """Known field in one region (region None: Model.region of its points).  Subclasses give field(k, eta, pts)
    and _tested(m, r, order, nthreads): <f, E>/ETA0, <f, H>, <n x f, E>/ETA0, <n x f, H> (4, ntri, nbf), tri.
    Not in Model.far: far is the field of the surface currents."""
    region = None

    def _points(self):
        return np.zeros((0, 3))

    def _add_rhs(self, m, b, order, nthreads):
        m._incident(b, self, order, nthreads)

    def _add_fields(self, m, r, pts, E, H):
        if m._where(self) == r:
            e, h = self.field(m.k[r], m.eta[r], pts)
            E, H = E + e, H + h
        return E, H


class PlaneWave(Incident):
    """E = e exp(ik d.r) in region (default 0)."""

    def __init__(self, d, e, region=0):
        d = np.asarray(d, float)
        self.d, self.e, self.region = d/np.linalg.norm(d), np.asarray(e, complex), region

    def field(self, k, eta, r):
        ph = np.exp(1j*k*(np.atleast_2d(r) @ self.d))[:, None]
        return self.e*ph, np.cross(self.d, self.e)/eta*ph

    def _tested(self, m, r, order, nthreads):
        Sr, tri = m._sub(r)
        out = np.zeros((4, Sr.N), complex)
        for rot in (False, True):
            P = en.pw(Sr, m.k[r], self.d, rot, order, nthreads)[:, :, 0]
            out[2*rot], out[2*rot + 1] = P @ self.e/ETA0, P @ (np.cross(self.d, self.e)/m.eta[r])
        return out.reshape(4, len(tri), m.nbf), tri


class Dipole(Incident):
    """Electric (kind 'e': moment p in A m, I l) or magnetic ('m': K l, V m) current elements at points r0, times
    amp.  r0, p: (3,) one dipole, or (n, 3) a set of elements (impressed current J dV, J dS or I dl sampled by a
    quadrature of the caller; points off the surfaces).  region None: Model.region of the points."""

    def __init__(self, r0, p, kind='e', amp=1.0, region=None):
        if kind not in ('e', 'm'):
            raise ValueError("Dipole kind 'e' or 'm'")
        self.r0, self.p, self.kind, self.amp, self.region = (np.asarray(r0, float), np.asarray(p, complex), kind,
                                                             amp, region)
        if self.r0.shape[-1] != 3 or self.r0.shape != self.p.shape or self.r0.ndim > 2:
            raise ValueError('Dipole r0, p: (3,) or (n, 3)')

    def _points(self):
        return np.atleast_2d(self.r0)

    def field(self, k, eta, r):
        """E, H (P, 3) of the elements alone in medium (k, eta)."""
        E = H = None
        for r0, p in zip(np.atleast_2d(self.r0), np.atleast_2d(self.p)):
            e, h = self._one(k, eta, r, r0, p)
            E, H = (e, h) if E is None else (E + e, H + h)
        return E, H

    def _one(self, k, eta, r, r0, p):
        d = np.atleast_2d(r) - r0
        R = np.linalg.norm(d, axis=1)[:, None]
        u = d/R
        g = np.exp(1j*k*R)/(4*np.pi*R)
        pu = u @ p

        def ee(et):
            return 1j*k*et*self.amp*g*((1 + 1j/(k*R) - 1/(k*R)**2)*p - (1 + 3j/(k*R) - 3/(k*R)**2)*pu[:, None]*u)
        he = self.amp*g*(1j*k - 1/R)*np.cross(u, p)
        return (ee(eta), he) if self.kind == 'e' else (-he, ee(1/eta))   # duality, eta -> 1/eta

    def _tested(self, m, r, order, nthreads):
        """Reciprocity: the field of each function f at the points (point entry), points in chunks of STRIPE."""
        Sr, tri = m._sub(r)
        k, eta = m.k[r], m.eta[r]
        pts, mom = np.atleast_2d(self.r0), np.atleast_2d(self.p)
        nc = max(1, en.STRIPE//(160*Sr.N))             # 10 complex values per function and point
        out = np.zeros((4, Sr.N), complex)
        for rot in (False, True):
            E = H = None
            for c0 in range(0, len(pts), nc):
                q = en.point(Sr, k, pts[c0:c0 + nc], order, nthreads, rot)
                for j in range(len(pts[c0:c0 + nc])):
                    A, G, C = (q[x][..., j] for x in ('A', 'gradPhi', 'C'))
                    if rot:                                # n x f is not div-conforming: its edge charge
                        G = G + m._edge_grad(tri, k, pts[c0 + j])
                    Ef = 1j*k*eta*A + 1j*eta/k*G           # field of f as an electric current
                    Hf = 1j*k/eta*A + 1j/(k*eta)*G         # field of f as a magnetic current, H part
                    p = mom[c0 + j]
                    if self.kind == 'e':                   # reciprocity
                        e, h = self.amp*(Ef @ p), self.amp*(C @ p)
                    else:
                        e, h = -self.amp*(C @ p), self.amp*(Hf @ p)
                    E, H = (e, h) if E is None else (E + e, H + h)
            out[2*rot], out[2*rot + 1] = E/ETA0, H
        return out.reshape(4, len(tri), m.nbf), tri


class Field(Incident):
    """Impressed field E, H = fn(pts) (P, 3) in region (e.g. a beam or the field of a source not in this
    module); tested by Gauss-Legendre on the collapsed square, n points per axis (default p + 8).  The field
    must be smooth on the triangles of the region (its sources away from them)."""

    def __init__(self, fn, region=0, n=None):
        self.fn, self.region, self.n = fn, region, n

    def field(self, k, eta, r):
        return self.fn(np.atleast_2d(r))

    def _tested(self, m, r, order, nthreads):
        return m._tested_field(r, self.fn, self.n or m.p + 8)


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


class Excitations:
    """Source and port part of Model."""

    def rhs(self, sources, order=0, nthreads=0):
        """Right-hand side (N,) of the sources (Source: PlaneWave, Dipole, Field, Gap, Feed)."""
        if not self._built:
            self.build()
        b = np.zeros(self.N, complex)
        for src in sources:
            if not isinstance(src, Source):
                raise TypeError('source: a Source (PlaneWave, Dipole, Field, Gap, Feed), not %s'
                                % type(src).__name__)
            src._add_rhs(self, b, order, nthreads)
        self._bcrows(b=b)
        return b

    def _incident(self, b, src, order, nthreads):
        """b += rows of the incident field of src in its region: tested fields times the row weights; closed
        Stack sheets: incident E_n, H_n (Eq. npsheet)."""
        r = self._where(src)
        V, tri = src._tested(self, r, order, nthreads)
        pos = {t: i for i, t in enumerate(tri)}
        stri, scls, sdof = self.slots[r]
        w = self.wrhs[r][scls]                                 # (nslot, 4)
        rows = np.einsum('sq,qsa->sa', w, V[:, [pos[t] for t in stri]])
        d, v = sdof.ravel(), rows.ravel()
        m = d != 0
        np.add.at(b, np.abs(d[m]) - 1, np.sign(d[m])*v[m])
        for a, A in enumerate(self.sets):
            if A.nps is not None and any(rr == r for rr, _, _ in A.sides):
                q = self._divn(A, src, r)*2j*self.k[r]*np.array([[ETA0/self.eta[r]], [self.eta[r]/ETA0]])
                ia, ib = self._npops(a)[:2]
                rj, rm = self._nprhs(a, q)
                b[ia] -= rj
                b[ib] -= rm

    def _where(self, src):
        """Region of the incident source src: src.region, or the one region of all its points."""
        if src.region is not None:
            r = src.region
        else:
            rs = np.unique(self.region(src._points()))
            if len(rs) != 1:
                raise ValueError('source points in regions %s: give one region' % rs.tolist())
            r = int(rs[0])
        if not 0 <= r < len(self.k):
            raise ValueError('source region %d: not a region of the model' % r)
        return r

    def _tested_field(self, r, fn, n):
        """<f, E>/ETA0, <f, H>, <n x f, E>/ETA0, <n x f, H> (4, ntri, nbf) of the field E, H = fn(pts) on the
        identity surface of region r: Gauss-Legendre, n points per axis on the collapsed square (Piola: f dS =
        J fh du); triangles in chunks of STRIPE bytes."""
        tri = np.unique(self.slots[r][0])
        s, w = np.polynomial.legendre.leggauss(n)
        s, w = (s + 1)/2, w/2
        a, c = np.meshgrid(s, s, indexing='ij')
        u, wq = np.stack([a.ravel(), (c*(1 - a)).ravel()], 1), np.outer(w*(1 - s), w).ravel()
        out = np.zeros((4, len(tri), self.nbf), complex)
        nc = max(1, en.STRIPE//(len(u)*(96*self.nbf + 96)))
        for t0 in range(0, len(tri), nc):
            tt = tri[t0:t0 + nc]
            if not self.curved:
                from rt import RT as FRT, physical
                val, jac = FRT(self.p).eval(u)
                V = self.S.x[tt].reshape(-1, 3, 3)
                f, _, _, nrm, D = physical(V, val, jac, self.nbf, self.p)
                x = V[:, None, 0] + np.einsum('qi,tic->tqc', u, V[:, 1:] - V[:, None, 0])
                W, nrm = wq[None]*D[:, None], np.broadcast_to(nrm[:, None], x.shape)
            else:
                from basis import RT as CRT
                from geometry import monomials
                cf, yu, yv = _curved_frame(self.S.x[tt], u)
                x = np.einsum('qm,tmc->tqc', monomials(u, 2), cf)
                nr = np.cross(yu, yv)
                nrm = nr/np.linalg.norm(nr, axis=2)[..., None]
                val = CRT(self.p).eval(u)[0]                               # (nbf, nq, 2)
                f = val[None, ..., :1]*yu[:, None] + val[None, ..., 1:]*yv[:, None]   # f dS/du
                W = np.broadcast_to(wq[None], x.shape[:2])
            E, H = (np.asarray(F, complex).reshape(x.shape) for F in fn(x.reshape(-1, 3)))
            nf = np.cross(nrm[:, None], f)
            for i, (g, F, s) in enumerate(((f, E, 1/ETA0), (f, H, 1), (nf, E, 1/ETA0), (nf, H, 1))):
                out[i, t0:t0 + nc] = np.einsum('tq,taqc,tqc->ta', W, g, F)*s
        return out, tri

    def _edge_grad(self, tri, k, r0, n=16):
        """Line-charge part of grad Phi of n x f at point r0, Eq. (edgeq): sum over the edges of each triangle
        of int grad_x g (f . dl), counter-clockwise; (len(tri) nbf, 3).  sinh rule (n points) at the foot of r0
        on the chord of each edge."""
        x, ref = self.S.x[tri], np.array([[0., 0], [1, 0], [0, 1]])
        if self.curved:
            from basis import RT as B
            c, scale = _curved_frame(x, ref[:1])[0], 1.0
        else:
            from rt import RT as B
            V = x.reshape(-1, 3, 3)
            c = np.zeros((len(tri), 6, 3))
            c[:, 0], c[:, 1], c[:, 2] = V[:, 0], V[:, 1] - V[:, 0], V[:, 2] - V[:, 0]
            D = np.linalg.norm(np.cross(c[:, 1], c[:, 2]), axis=1)
            scale = np.repeat(np.sqrt(D)[:, None], self.nbf, axis=1)           # as rt.physical
            scale[:, :3*self.p] = np.repeat(np.linalg.norm(V[:, [2, 0, 1]] - V[:, [1, 2, 0]], axis=2), self.p, axis=1)
            scale = scale.T[:, :, None, None]
        y = lambda u: (c[:, None, 0] + u[..., :1]*c[:, None, 1] + u[..., 1:]*c[:, None, 2] + u[..., :1]**2*c[:, None, 3]
                       + u[..., :1]*u[..., 1:]*c[:, None, 4] + u[..., 1:]**2*c[:, None, 5])
        a, e = ref, ref[[1, 2, 0]] - ref                                       # edge l: a_l + s e_l, s in (0, 1)
        P1, ch = y(a[None]), y((a + e)[None]) - y(a[None])                     # (nt, 3, 3): chord
        L2 = np.einsum('tlc,tlc->tl', ch, ch)
        s0 = np.einsum('tlc,tlc->tl', r0 - P1, ch)/L2                          # foot of r0 on the chord
        h = np.maximum(np.linalg.norm(r0 - P1 - s0[..., None]*ch, axis=2)/np.sqrt(L2), 1e-12)
        g, w = np.polynomial.legendre.leggauss(n)
        a0, a1 = np.arcsinh(-s0/h), np.arcsinh((1 - s0)/h)
        mu = a0[..., None] + (a1 - a0)[..., None]*(g + 1)/2
        s = s0[..., None] + h[..., None]*np.sinh(mu)                           # (nt, 3, n)
        ds = h[..., None]*np.cosh(mu)*(a1 - a0)[..., None]*w/2
        u = (a[None, :, None] + s[..., None]*e[None, :, None]).reshape(len(tri), -1, 2)
        ee = np.repeat(e, n, axis=0)[None]                                     # (1, 3 n, 2)
        yu = c[:, None, 1] + 2*u[..., :1]*c[:, None, 3] + u[..., 1:]*c[:, None, 4]
        yv = c[:, None, 2] + u[..., :1]*c[:, None, 4] + 2*u[..., 1:]*c[:, None, 5]
        val = B(self.p).eval(u.reshape(-1, 2))[0].reshape(self.nbf, len(tri), -1, 2)
        f = (val[..., :1]*yu + val[..., 1:]*yv)/np.linalg.norm(np.cross(yu, yv), axis=2)[..., None]*scale
        fdl = np.einsum('atqc,tqc->atq', f, yu*ee[..., :1] + yv*ee[..., 1:])*ds.reshape(len(tri), -1)
        d = r0 - y(u)
        R = np.linalg.norm(d, axis=2)
        dG = np.exp(1j*k*R)/(4*np.pi*R)*(1j*k - 1/R)/R                         # grad_x g = d dG
        return np.einsum('atq,tq,tqc->tac', fdl, dG, d).reshape(-1, 3)

    def _bind(self, g):
        """Cut of gap g: Gauss points x, weights w, line current Mt (nq, 3) = V' t, V', sides; cut[set] =
        (unknowns, flux along nu)."""
        if getattr(g, 'model', None) is self:
            return
        if not self._built:
            self.build()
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
        g.sides = [(faces[0].plus, 1, 1), (faces[0].minus, -1, -1)]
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
        x, tan, nrm = np.concatenate(x), np.concatenate(tan), np.concatenate(nrm)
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
            cf = np.array([np.zeros(6) if not any(rr == r for rr, _, _ in A.sides) or A.bc is not None
                           or not self._roww(A, r) else
                           (self._scol(A, r, sg, False) if A.ms is None or r == A.ms[0] else np.zeros(6))
                           if A.zsh is not None else self._roww(A, r)*
                           self._pair(A, G, r, [s for rr, s, _ in A.sides if rr == r][0]*sg,
                                      [t for rr, _, t in A.sides if rr == r][0], False) for A in self.sets])
            if cf[:, [NL, NK]].any():
                raise ValueError('gap with n x rows')
            fv = (pos[stri][:, None]*self.nbf + np.arange(self.nbf))
            v = cf[scls, L][:, None]*Lf[fv] + cf[scls, K][:, None]*Kf[fv]
            d = sdof.ravel()
            m = d != 0
            np.add.at(b, np.abs(d[m]) - 1, -np.sign(d[m])*v.ravel()[m])
            for c, (idx, fl) in g.cut.items():
                A = self.sets[c]
                for rr, sa, ta in A.sides:
                    if rr == r:
                        b[A.off + idx] -= 0.5*ta*cf[c, K]*g.V*fl/ETA0
        self._bcrows(b=b)
        return b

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
