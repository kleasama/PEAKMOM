"""Exact fields of concentric spherical layers: N interfaces, dielectric, PEC, PMC or IBC core (E_t = zs r x H),
impedance sheets (sheets {s: Z 2 x 2}: E_t = Z (J_a, J_b) at interface s, J_a = r x H outside, J_b = -r x H
inside), plane wave and electric or magnetic dipoles (mom_core model sources) in any region.  e^{-iwt}.

Regions 0 (exterior) .. L (core); interface s (radius r_s, decreasing) lies between regions s - 1 and s.
Region field E = sum a z^j M + c z^h M + b z^j N + d z^h N, M = z X_nm, N = curl M/k, H = curl E/(ik eta).
Tangential E, H continuous per (n, m): TE rows z, Dz/eta; TM rows Dz, z/eta.  PEC: E rows only; PMC: H rows.
Primary waves of the sources are known columns; one small system per n and wave type, solved in mpmath.
"""
import os
import sys
import warnings

import mpmath as mp
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, 'mom_core'))
from model import ETA0, Dipole, PlaneWave    # noqa: E402

mp.mp.dps = 30
TE, TM = 0, 1
TAIL = 1e-6                       # tail above this: fields() warns, layered.py drops the probe


def medium(k0, eps, mu):
    """Wavenumber (Im >= 0) and impedance of relative eps, mu."""
    m = np.sqrt(complex(eps)*complex(mu))
    return k0*(m if m.imag >= 0 else -m), ETA0*np.sqrt(complex(mu)/complex(eps))


def _sph(r):
    """R, theta (kept 1e-12 off the poles, where X is 0/0), phi, unit vectors."""
    r = np.atleast_2d(np.asarray(r, float))
    R = np.linalg.norm(r, axis=1)
    th = np.clip(np.arccos(np.clip(r[:, 2]/R, -1, 1)), 1e-12, np.pi - 1e-12)
    return R, th, np.arctan2(r[:, 1], r[:, 0]), r/R[:, None]


_RAD = {}
NTOP = 402


def _rad(n, x):
    """j, Dj, h, Dh of order n at x (mpmath), from tables per x: j by downward recurrence from NTOP,
    y upward from y_0, y_1 (both stable); Dz = z_{n-1} - n z_n/x."""
    key = complex(x)
    if key not in _RAD:
        x = mp.mpc(x)
        s = mp.sqrt(mp.pi/(2*x))
        j = [mp.mpc(0)]*(NTOP + 2)
        j[NTOP + 1], j[NTOP] = s*mp.besselj(NTOP + 1.5, x), s*mp.besselj(NTOP + 0.5, x)
        for m in range(NTOP, 0, -1):
            j[m - 1] = (2*m + 1)/x*j[m] - j[m + 1]
        y = [s*mp.bessely(0.5, x), s*mp.bessely(1.5, x)]
        for m in range(1, NTOP):
            y.append((2*m + 1)/x*y[m] - y[m - 1])
        h = [a + 1j*b for a, b in zip(j, y)]
        _RAD[key] = [(j[m], j[m - 1] - m*j[m]/x, h[m], h[m - 1] - m*h[m]/x) for m in range(1, NTOP)]
    return _RAD[key][n - 1]


class _Ang:
    """Y_nm, X_nm (m = -n..n) at directions th, ph for n = 1, 2, ... in turn: orthonormal P_l^m(cos th)
    and d/d th by the recurrence in l, two rows kept (Condon-Shortley phase)."""

    def __init__(self, th, ph):
        self.th, self.ph = np.atleast_1d(th), np.atleast_1d(ph)
        self.c, self.s = np.cos(self.th), np.sin(self.th)
        self.l, self.cur, self.dcur = 0, np.full((1,) + self.th.shape, 1/np.sqrt(4*np.pi)), np.zeros((1,) + self.th.shape)
        self.prev = self.dprev = None
        sp, cp = np.sin(self.ph), np.cos(self.ph)
        self.the = np.stack([self.c*cp, self.c*sp, -self.s], -1)
        self.phe = np.stack([-sp, cp, 0*self.th], -1)

    def _step(self):
        l, c, s, P, dP = self.l + 1, self.c, self.s, self.cur, self.dcur
        new, dnew = np.zeros((l + 1,) + c.shape), np.zeros((l + 1,) + c.shape)
        if l >= 2:
            m = np.arange(l - 1)[:, None]
            a = np.sqrt((4*l*l - 1)/(l*l - m*m))
            b = np.sqrt(((l - 1)**2 - m*m)/(4*(l - 1)**2 - 1))
            new[:l - 1] = a*(c*P[:l - 1] - b*self.prev[:l - 1])
            dnew[:l - 1] = a*(c*dP[:l - 1] - s*P[:l - 1] - b*self.dprev[:l - 1])
        f = np.sqrt(2*l + 1)
        new[l - 1], dnew[l - 1] = f*c*P[l - 1], f*(c*dP[l - 1] - s*P[l - 1])
        f = -np.sqrt((2*l + 1)/(2*l))
        new[l], dnew[l] = f*s*P[l - 1], f*(c*P[l - 1] + s*dP[l - 1])
        self.prev, self.dprev, self.cur, self.dcur, self.l = P, dP, new, dnew, l

    def __call__(self, n):
        """Y (2n+1, P), X (2n+1, P, 3); n must not decrease between calls."""
        while self.l < n:
            self._step()
        m = np.arange(-n, n + 1)[:, None]
        sg = np.where(m < 0, (-1.0)**np.abs(m), 1.0)             # Y_{n,-m} = (-1)^m conj(Y_nm)
        e = np.exp(1j*m*self.ph[None])
        Y, dY = sg*self.cur[np.abs(m[:, 0])]*e, sg*self.dcur[np.abs(m[:, 0])]*e
        X = (-m[..., None]*Y[..., None]/self.s[None, :, None]*self.the
             - 1j*dY[..., None]*self.phe)/np.sqrt(n*(n + 1))
        return Y, X


def _zeta(n, x):
    """j, Dj, h, Dh (numpy, complex x array); Dz = z_{n-1} - n z_n/x."""
    from scipy.special import spherical_jn, spherical_yn
    x = np.asarray(x, complex)
    j0, j1 = spherical_jn(n - 1, x), spherical_jn(n, x)
    h0, h1 = j0 + 1j*spherical_yn(n - 1, x), j1 + 1j*spherical_yn(n, x)
    return j1, j0 - n*j1/x, h1, h0 - n*h1/x


def element(k, eta, r0, p, amp, n, kind, ang):
    """Primary-wave coefficients (m = -n..n) of an element: TE j, TE h, TM j, TM h.
    j: the wave for r < |r0|, h: for r > |r0|.  ang: _Ang at r0."""
    R0, th, ph, u = _sph(r0)
    z0 = k*R0[0]
    j, Dj, h, Dh = (complex(v) for v in _rad(n, z0))
    Y, X = ang(n)
    Y, X = Y[:, 0].conj(), X[:, 0].conj()
    rxX = np.cross(u[0], X)
    s = -k**2*(eta if kind == 'e' else 1/eta)*amp
    pM = X @ p
    q = -1j*np.sqrt(n*(n + 1))/z0*Y*(u[0] @ p)
    c = [s*h*pM, s*j*pM, s*(q*h + Dh*(rxX @ p)), s*(q*j + Dj*(rxX @ p))]
    if kind == 'm':                                   # duality: E_m = i eta (alpha N + beta M)
        c = [1j*eta*c[2], 1j*eta*c[3], 1j*eta*c[0], 1j*eta*c[1]]
    return c


class Layered:
    """radii (L,) decreasing; media (eps, mu) per region 0..L (dielectric core) or 0..L-1 with core
    'pec', 'pmc' or 'ibc' (zs, ohm); sheets {interface s: Z (2, 2) ohm}.  sources: PlaneWave, Dipole.  k0:
    free-space wavenumber."""

    def __init__(self, k0, radii, media, core=None, sources=(), nmax=None, tol=1e-12, zs=0, sheets=None):
        self.k0, self.r, self.core, self.zs = k0, np.asarray(radii, float), core, zs
        self.sheets = sheets or {}
        L = len(self.r)
        if not (np.all(np.diff(self.r) < 0) and len(media) == (L if core else L + 1)):
            raise ValueError('radii must decrease; one medium per layer, and the exterior')
        self.L, self.R = L, len(media)
        kz = [medium(k0, *m) for m in media]
        self.k, self.eta = [z[0] for z in kz], [z[1] for z in kz]
        self.src = list(sources)
        for s in self.src:
            s.ang = _Ang(*_sph(s.d if isinstance(s, PlaneWave) else s.r0)[1:3])
            if isinstance(s, Dipole):
                s.region = self.region(s.r0)
                if s.region >= self.R:
                    raise ValueError('dipole inside the conducting core')
        unk = [(0, 'h')] + [(i, t) for i in range(1, self.R) for t in 'jh' if t == 'j' or i < L]
        kno = [(q, t) for q in range(self.R) for t in 'jh' if (t == 'j' and q < L) or (t == 'h' and q > 0)]
        self.unk, self.kno = unk, kno
        size = max([abs(k)*r for k, r in zip(self.k, np.r_[self.r[0], self.r])]
                   + [abs(self.k[s.region])*np.linalg.norm(s.r0) for s in self.src if isinstance(s, Dipole)])
        nmin = int(size + 4*size**(1/3) + 10)
        self.coef = []                                   # per n: {(region, 'j'|'h'): (TE, TM) arrays over m}
        n, small, ref = 1, 0, 0.0
        while n <= (nmax or 400):
            c = self._order(n)
            if c is None:
                break
            self.coef.append(c)
            mag = max(np.abs(v).max() for key, w in c.items() if key[0] == 0 for v in w)
            ref = max(ref, mag)
            if nmax is None and n >= nmin:
                small = small + 1 if mag <= tol*ref else 0
                if small >= 3:
                    break
            n += 1
        self.nmax, self.tol, self.cap = len(self.coef), tol, max(nmax or 0, 400)

    def _ratio(self, pts):
        """Ratio q (P,) of successive orders at pts.  In the region of a source at r0 the direct field is the
        closed form; its images in the interfaces r_s fall as (R r0/r_s^2)^n or (r_s^2/(R r0))^n.  In another
        region the terms fall as (R</R>)^n."""
        R = np.linalg.norm(np.atleast_2d(pts), axis=1)
        reg, q = np.sum(R[:, None] < self.r[None], 1), np.zeros_like(R)
        for s in self.src:
            if isinstance(s, Dipole):
                r0 = np.linalg.norm(s.r0)
                v = R[:, None]*r0/self.r[None]**2
                img = np.where(v < 1, v, 1/np.maximum(v, 1e-300)).max(1)
                q = np.maximum(q, np.where(reg == s.region, img, np.minimum(R, r0)/np.maximum(R, r0)))
        return np.minimum(q, 0.999)

    def _extend(self, pts):
        """More orders for fields at pts, to q^n < tol (q: _ratio)."""
        q = self._ratio(pts).max()
        need = int(np.ceil(np.log(self.tol)/np.log(q))) if q > 0 else 0
        for n in range(len(self.coef) + 1, min(need, self.cap) + 1):
            c = self._order(n)
            if c is None:                                 # past the double range: n stays capped
                self.cap = n - 1
                break
            self.coef.append(c)

    def tail(self, pts):
        """Estimate (P,) of the first dropped order over the largest, q^orders, at pts.  Far above tol: the
        orders stopped at the double range (a source in a thin layer) and the field there is not converged."""
        self._extend(pts)
        return self._ratio(pts)**len(self.coef)

    def region(self, r0):
        R0 = np.linalg.norm(r0)
        return int(np.sum(R0 < self.r))

    def _rows(self, n):
        """Full matrix over slots (unknown and known, per interface) for TE and TM (mpmath)."""
        slots = [('u',) + s for s in self.unk] + [('k',) + s for s in self.kno]
        rows = [[], []]
        rad = {}
        for s in range(1, self.L + 1):
            rr = self.r[s - 1]
            for w in (TE, TM):
                for kind in ('E', 'H'):
                    if s == self.L and self.core in ('pec', 'ibc') and kind == 'H':
                        continue
                    if s == self.L and self.core == 'pmc' and kind == 'E':
                        continue
                    ibc = s == self.L and self.core == 'ibc'
                    Zs = self.sheets.get(s)
                    row = []
                    for sl in slots:
                        tag, q, t = sl
                        v = 0
                        if q in (s - 1, s) and q < self.R:
                            if tag == 'k' and not ((t == 'j' and q == s - 1) or (t == 'h' and q == s)):
                                v = 0
                            else:
                                if (q, s) not in rad:
                                    rad[q, s] = _rad(n, self.k[q]*rr)
                                j, Dj, h, Dh = rad[q, s]
                                z, Dz = (j, Dj) if t == 'j' else (h, Dh)
                                et = mp.mpc(self.eta[q])
                                Ev, Hv = (z, Dz/et) if w == TE else (Dz, z/et)
                                c = 1j if w == TE else -1j          # E_t = Zs r x H: E row = c Zs H row
                                if Zs is not None:                  # E_a, E_b = Z (J_a, J_b), J = +-r x H
                                    a = q == s - 1
                                    if kind == 'E':
                                        v = Ev - c*Zs[0][0]*Hv if a else c*Zs[0][1]*Hv
                                    else:
                                        v = -c*Zs[1][0]*Hv if a else Ev + c*Zs[1][1]*Hv
                                else:
                                    v = Ev if kind == 'E' else Hv
                                    if ibc:
                                        v -= c*self.zs*Hv
                                    if q == s:
                                        v = -v
                        row.append(v)
                    rows[w].append(row)
        nu = len(self.unk)
        out = []
        for w in (TE, TM):
            M = mp.matrix(rows[w])
            Au = M[:, :nu]
            B = -M[:, nu:]
            out.append((Au, B))
        return out

    def _order(self, n):
        """Coefficients of order n: {(region, 'j'|'h'): (TE (2n+1,), TM (2n+1,))} of the unknown waves;
        None past the double range (|h_n| > 1e250 at an interface or a source)."""
        xs = [self.k[q]*r for s, r in enumerate(self.r, 1) for q in (s - 1, s) if q < self.R]
        xs += [self.k[s.region]*np.linalg.norm(s.r0) for s in self.src if isinstance(s, Dipole)]
        if any(abs(_rad(n, x)[2]) > 1e250 for x in xs):
            return None
        known = {s: [np.zeros(2*n + 1, complex), np.zeros(2*n + 1, complex)] for s in self.kno}
        for src in self.src:
            if isinstance(src, PlaneWave):
                _, X = src.ang(n)
                X = X[:, 0].conj()
                known[(0, 'j')][TE] += 4*np.pi*1j**n*(X @ src.e)
                known[(0, 'j')][TM] += 4*np.pi*1j**(n - 1)*(np.cross(src.d, X) @ src.e)
            else:
                q = src.region
                c = element(self.k[q], self.eta[q], src.r0, src.p, src.amp, n, src.kind, src.ang)
                for key, te, tm in (((q, 'j'), c[0], c[2]), ((q, 'h'), c[1], c[3])):
                    if key in known:
                        known[key][TE] += te
                        known[key][TM] += tm
        out = {s: [None, None] for s in self.unk}
        for w, (Au, B) in enumerate(self._rows(n)):
            X = _inverse(Au)
            T = X*B                                       # entries may pass the double range
            res = np.zeros((len(self.unk), 2*n + 1), complex)
            for kk, s in enumerate(self.kno):
                v = known[s][w]
                sc = np.abs(v).max()
                if sc == 0:
                    continue
                for i in range(len(self.unk)):            # (T sc) is the response to a unit-size source
                    res[i] += complex(T[i, kk]*sc)*(v/sc)
            if not np.all(np.isfinite(res)):
                return None
            for i, s in enumerate(self.unk):
                out[s][w] = res[i]
        return out

    def far(self, rhat):
        """Far pattern (P, 3) of region 0 without its own sources: E = F e^{ik_0 r}/r."""
        _, th, ph, u = _sph(rhat)
        F, ang = np.zeros((len(th), 3), complex), _Ang(th, ph)
        for n, c in enumerate(self.coef, 1):
            _, X = ang(n)
            te, tm = c[(0, 'h')]
            F += ((-1j)**(n + 1)*np.einsum('m,mpc->pc', te, X)
                  + (-1j)**n*np.cross(u, np.einsum('m,mpc->pc', tm, X)))/self.k[0]
        return F

    def fields(self, pts):
        """Total E, H (P, 3) at points off the interfaces; zero in a PEC or PMC core."""
        pts = np.atleast_2d(np.asarray(pts, float))
        bad = int(np.sum(self.tail(pts) > TAIL))
        if bad:
            warnings.warn(f'series stopped at order {len(self.coef)}: field not converged at {bad} points')
        E, H = np.zeros((len(pts), 3), complex), np.zeros((len(pts), 3), complex)
        reg = np.array([self.region(x) for x in pts])
        need = np.ceil(np.log(self.tol)/np.log(np.maximum(self._ratio(pts), 1e-300)))
        need = 2**np.ceil(np.log2(np.clip(need, self.nmax, len(self.coef))))     # orders per point, in octaves
        for q, n in {(a, b) for a, b in zip(reg, need) if a < self.R}:
            sel = np.nonzero((reg == q) & (need == n))[0]
            E[sel], H[sel] = self._region_fields(q, pts[sel], int(n))
        return E, H

    def _region_fields(self, q, pts, nmax):
        R, th, ph, u = _sph(pts)
        k, eta = self.k[q], self.eta[q]
        E, H = np.zeros((len(pts), 3), complex), np.zeros((len(pts), 3), complex)
        x, ang = k*R, _Ang(th, ph)
        for n, c in enumerate(self.coef[:nmax], 1):
            Y, X = ang(n)
            rxX = np.cross(u[None], X)
            rad = 1j*np.sqrt(n*(n + 1))/x
            j, Dj, h, Dh = _zeta(n, x)
            for t, z, Dz in (('j', j, Dj), ('h', h, Dh)):
                if (q, t) not in c:
                    continue
                te, tm = c[(q, t)]
                a = np.einsum('m,mpc->pc', te, X)
                b = np.einsum('m,mpc->pc', tm, X)
                br = np.einsum('m,mpc->pc', tm, rxX)
                ar = np.einsum('m,mpc->pc', te, rxX)
                ya, yb = te @ Y, tm @ Y
                E += z[:, None]*a + Dz[:, None]*br + (rad*z*yb)[:, None]*u
                H += (Dz[:, None]*ar + (rad*z*ya)[:, None]*u + z[:, None]*b)/(1j*eta)
        for s in self.src:
            if isinstance(s, PlaneWave) and q == 0:
                ph_ = np.exp(1j*k*(pts @ s.d))[:, None]
                E += s.e*ph_
                H += np.cross(s.d, s.e)/eta*ph_
            elif isinstance(s, Dipole) and s.region == q:
                e, hh = s.field(k, eta, pts)
                E += e
                H += hh
        return E, H


def _inverse(A):
    """inv(A): rows and columns scaled to unit size, then Gauss-Jordan with partial pivoting.  No absolute
    pivot test (mp.inverse has one): thin layers give pivots far below 1 that still carry full relative
    accuracy."""
    n = A.rows
    r = [1/max(abs(A[i, j]) for j in range(n)) for i in range(n)]
    c = [1/max(abs(A[i, j])*r[i] for i in range(n)) for j in range(n)]
    M = [[A[i, j]*r[i]*c[j] for j in range(n)] + [mp.mpf(i == j) for j in range(n)] for i in range(n)]
    for k in range(n):
        p = max(range(k, n), key=lambda i: abs(M[i][k]))
        M[k], M[p] = M[p], M[k]
        M[k] = [v/M[k][k] for v in M[k]]
        for i in range(n):
            if i != k and M[i][k] != 0:
                M[i] = [a - M[i][k]*b for a, b in zip(M[i], M[k])]
    X = mp.matrix(n, n)
    for i in range(n):
        for j in range(n):
            X[i, j] = M[i][n + j]*c[i]*r[j]
    return X


def far_error(F, Fr, w):
    """Relative L2 of far fields (P, 3) against Fr, weights w (P,) of mo.directions()."""
    return float(np.sqrt(w @ np.sum(abs(F - Fr)**2, 1)/(w @ np.sum(abs(Fr)**2, 1))))


def rcs(F):
    """Bistatic RCS 4 pi |F|^2 for unit incident amplitude."""
    return 4*np.pi*np.sum(abs(F)**2, 1)


