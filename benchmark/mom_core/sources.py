"""Excitations: the Source protocol, incident fields (PlaneWave, Dipole, Field), right-hand sides."""
import numpy as np

import engine as en
from basis import RT as RefRT
from geometry import CORNERS, monomials
from media import ETA0
from rt import scales

EDGE_N = ((1.5, 8), (0.4, 16), (0.15, 24), (0.05, 32), (0.015, 48), (0, 64))   # _edge_grad: (distance above, points)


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
    and _tested(m, r, order, nthreads): <f, E>/ETA0, <f, H>, <n x f, E>/ETA0, <n x f, H> (4, ntri, nbf), tri;
    zero for the test functions without a row weight in region r (_passes).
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
    """E = e exp(ik d.r) in region (default 0); e normal to d."""

    def __init__(self, d, e, region=0):
        d, e = np.asarray(d, float), np.asarray(e, complex)
        nd = np.linalg.norm(d)
        if not (nd > 0 and abs(e @ d) <= 1e-9*nd*np.linalg.norm(e)):
            raise ValueError('PlaneWave: direction d not zero, e normal to d')
        self.d, self.e, self.region = d/nd, e, region

    def field(self, k, eta, r):
        ph = np.exp(1j*k*(np.atleast_2d(r) @ self.d))[:, None]
        return self.e*ph, np.cross(self.d, self.e)/eta*ph

    def _tested(self, m, r, order, nthreads):
        Sr, tri = m._sub(r)
        out = np.zeros((4, Sr.N), complex)
        for rot in m._passes(r):
            P = en.pw(Sr, m.k[r], self.d, rot, order, nthreads)[:, :, 0]
            out[2*rot], out[2*rot + 1] = P @ self.e/ETA0, P @ (np.cross(self.d, self.e)/m.eta[r])
        return out.reshape(4, len(tri), m.nbf), tri


class Dipole(Incident):
    """Electric (kind 'e': moment p in A m, I l) or magnetic ('m': K l, V m) current elements at points r0, times
    amp.  r0, p: (3,) one dipole, or (n, 3) a set of elements (impressed current J dV, J dS or I dl sampled by a
    quadrature of the caller; points off the surfaces).  region None: Model.region of the points; a given region is
    checked against it (_where)."""

    def __init__(self, r0, p, kind='e', amp=1.0, region=None):
        if kind not in ('e', 'm'):
            raise ValueError("Dipole kind 'e' or 'm'")
        self.r0, self.p, self.kind, self.amp, self.region = (np.asarray(r0, float), np.asarray(p, complex), kind,
                                                             amp, region)
        if self.r0.shape[-1:] != (3,) or self.r0.shape != self.p.shape or self.r0.ndim > 2 or not self.r0.size:
            raise ValueError('Dipole r0, p: (3,) or (n, 3), n > 0')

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
        for rot in m._passes(r):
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


class Excitations:
    """Source part of Model.  Needs: sets, slots, wrhs, _sub, _at, _regions (core.py), _divn, _nprhs (sheets.py).
    Gives: rhs."""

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
        stri, sset, sdof = self.slots[r]
        w = self.wrhs[r][sset]                                 # (nslot, 4)
        en.scatter(b, sdof, np.einsum('sq,qsa->sa', w, V[:, [pos[t] for t in stri]]))
        for a, A in enumerate(self.sets):
            if A.nps is not None and A.side(r):
                q = self._divn(A, src, r)*2j*self.k[r]*np.array([[ETA0/self.eta[r]], [self.eta[r]/ETA0]])
                ia, ib = self._npops(a)[:2]
                rj, rm = self._nprhs(a, q)
                b[ia] -= rj
                b[ib] -= rm

    def _passes(self, r):
        """Test functions (False: f, True: n x f) with a row weight in region r."""
        return [rot for rot in (False, True) if self.wrhs[r][:, 2*rot:2*rot + 2].any()]

    def _where(self, src):
        """Region of the incident source src: src.region, or the one region of all its points.  A given region must be
        the region of the points; no check in the layer of a curved face and at an open boundary (_regions)."""
        pts = src._points()
        if src.region is not None:
            r = src.region
        else:
            rs = np.unique(self.region(pts))
            if len(rs) != 1:
                raise ValueError('source points in regions %s: give one region' % rs.tolist())
            r = int(rs[0])
        if not 0 <= r < len(self.k):
            raise ValueError('source region %d: not a region of the model' % r)
        if src.region is not None and len(pts):
            q, layer, rim = self._regions(pts)
            q = np.unique(q[~(layer | rim)])
            if (q != r).any():
                raise ValueError('source points in regions %s, not %d' % (q.tolist(), r))
        return r

    def _tested_field(self, r, fn, n):
        """<f, E>/ETA0, <f, H>, <n x f, E>/ETA0, <n x f, H> (4, ntri, nbf) of the field E, H = fn(pts) on the
        identity surface of region r: Gauss-Legendre, n points per axis on the collapsed square (Piola: f dS =
        J fh du); triangles in chunks of STRIPE bytes."""
        tri = np.unique(self.slots[r][0])
        u, wq = self._quad(n)
        out = np.zeros((4, len(tri), self.nbf), complex)
        nc = max(1, en.STRIPE//(len(u)*(96*self.nbf + 96)))
        for t0 in range(0, len(tri), nc):
            tt = tri[t0:t0 + nc]
            x, f, _, nrm, W, _ = self._at(tt, u, wq)
            E, H = (np.asarray(F, complex).reshape(x.shape) for F in fn(x.reshape(-1, 3)))
            for rot in self._passes(r):
                g = np.cross(nrm[:, None], f) if rot else f
                for i, F, s in ((0, E, 1/ETA0), (1, H, 1)):
                    out[2*rot + i, t0:t0 + nc] = np.einsum('tq,taqc,tqc->ta', W, g, F)*s
        return out, tri

    def _edge_grad(self, tri, k, r0):
        """Line-charge part of grad Phi of n x f at point r0, Eq. (edgeq): sum over the edges of each triangle
        of int grad_x g (f . dl), counter-clockwise; (len(tri) nbf, 3).  sinh rule at the foot of r0 on each edge
        y(s) (curved: Newton), points by the distance over the edge length (EDGE_N)."""
        c, scale = self._map(tri), np.ones((self.nbf, len(tri)))
        if not self.curved:
            V = self.S.x[tri].reshape(-1, 3, 3)
            scale = scales(V, np.linalg.norm(np.cross(c[:, 1], c[:, 2]), axis=1), self.nbf, self.p).T
        a, e = CORNERS, CORNERS[[1, 2, 0]] - CORNERS                           # edge l: a_l + s e_l, s in (0, 1)
        y0, ym, y1 = np.einsum('jlm,tmc->jtlc', monomials(a + np.array([0, 0.5, 1])[:, None, None]*e, 2), c)
        q2 = 2*(y0 + y1 - 2*ym)                                                # y = y0 + s q1 + s^2 q2
        q1, dot = y1 - y0 - q2, lambda p, q: np.einsum('tlc,tlc->tl', p, q)
        s0 = np.clip(dot(r0 - y0, y1 - y0)/dot(y1 - y0, y1 - y0), 0, 1)
        for _ in range(8 if self.curved else 0):
            d, dy = r0 - y0 - s0[..., None]*(q1 + s0[..., None]*q2), q1 + 2*s0[..., None]*q2
            s0 = np.clip(s0 + dot(d, dy)/np.maximum(dot(dy, dy) - 2*dot(d, q2), dot(dy, dy)/2), 0, 1)
        d, dy = r0 - y0 - s0[..., None]*(q1 + s0[..., None]*q2), q1 + 2*s0[..., None]*q2
        h = np.maximum(np.sqrt(dot(d, d)/dot(dy, dy)), 1e-12)
        out, far = np.zeros((len(tri), self.nbf, 3), complex), np.inf
        for near, n in EDGE_N:
            t, l = np.nonzero((h > near) & (h <= far))
            far = near
            if not len(t):
                continue
            g, w = np.polynomial.legendre.leggauss(n)
            ht, st = h[t, l][:, None], s0[t, l][:, None]
            m0, m1 = np.arcsinh(-st/ht), np.arcsinh((1 - st)/ht)
            mu = m0 + (m1 - m0)*(g + 1)/2
            s, ds = st + ht*np.sinh(mu), ht*np.cosh(mu)*(m1 - m0)*w/2          # (ne, n)
            u, ct = a[l][:, None] + s[..., None]*e[l][:, None], c[t][:, :, None]
            yu = ct[:, 1] + 2*u[..., :1]*ct[:, 3] + u[..., 1:]*ct[:, 4]
            yv = ct[:, 2] + u[..., :1]*ct[:, 4] + 2*u[..., 1:]*ct[:, 5]
            val = RefRT(self.p).eval(u.reshape(-1, 2))[0].reshape((self.nbf,) + u.shape)
            dl = (yu*e[l][:, None, :1] + yv*e[l][:, None, 1:])*(ds/np.linalg.norm(np.cross(yu, yv), axis=2))[..., None]
            fdl = np.einsum('atqc,tqc->atq', val[..., :1]*yu + val[..., 1:]*yv, dl)*scale[:, t, None]
            d = r0 - np.einsum('tqm,tmc->tqc', monomials(u, 2), c[t])
            R = np.linalg.norm(d, axis=2)
            dG = np.exp(1j*k*R)/(4*np.pi*R)*(1j*k - 1/R)/R                     # grad_x g = d dG
            np.add.at(out, t, np.einsum('atq,tq,tqc->tac', fdl, dG, d))
        return out.reshape(-1, 3)
