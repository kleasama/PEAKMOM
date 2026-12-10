"""Coated sphere with a current element in the coating: exact series (vector spherical wave functions).

e^{-iwt}.  Media 1 (r > b), 2 (a < r < b, coating, holds the source), 3 (r < a, core).  Source: current
element Il p at r0 in medium 2.  Per region E = sum a M^j + b N^j + c M^h + d N^h with M = z_n(kr) X_nm,
N = curl M/k, X_nm = L Y_nm/sqrt(n(n+1)); H = curl E/(i k eta).  Primary field: E_p = i k eta Il G.p,
G = ik sum [M^h(r) M~^j(r0) + N^h(r) N~^j(r0)] (r > r0; j and h swap for r < r0; ~: angular parts conjugated).
Tangential E and H continuous at r = a, b: one 4 x 4 system per n and wave type (TE, TM), solved in mpmath.
"""
import mpmath as mp
import numpy as np

ETA0 = 376.730313668
mp.mp.dps = 30


def medium(k0, eps, mu):
    """Wavenumber (Im >= 0) and impedance of relative eps, mu."""
    m = np.sqrt(complex(eps)*complex(mu))
    if m.imag < 0:
        m = -m
    return k0*m, ETA0*np.sqrt(complex(mu)/complex(eps))


def _rad(n, x):
    """j, Dj, h, Dh at x (mpmath); Dz = z/x + z' = z_{n-1} - n z_n/x."""
    x = mp.mpc(x)
    s = mp.sqrt(mp.pi/(2*x))
    j0, j1 = s*mp.besselj(n - 0.5, x), s*mp.besselj(n + 0.5, x)
    y0, y1 = s*mp.bessely(n - 0.5, x), s*mp.bessely(n + 0.5, x)
    h0, h1 = j0 + 1j*y0, j1 + 1j*y1
    return j1, j0 - n*j1/x, h1, h0 - n*h1/x


def _solve(A, b):
    """A x = b with rows and columns scaled to unit size (mpmath)."""
    n = A.rows
    r = [1/max(abs(A[i, j]) for j in range(n)) for i in range(n)]
    c = [1/max(abs(A[i, j])*r[i] for i in range(n)) for j in range(n)]
    S = mp.matrix(n, n)
    for i in range(n):
        for j in range(n):
            S[i, j] = A[i, j]*r[i]*c[j]
    y = mp.lu_solve(S, mp.matrix([b[i]*r[i] for i in range(n)]))
    return [y[j]*c[j] for j in range(n)]


def _c(z):
    return complex(z)


def _legendre(n, th):
    """Orthonormal P_n^m(cos th), m = 0..n, Condon-Shortley phase: (n + 1, P); th may be complex."""
    c, s = np.cos(th), np.sin(th)
    P = np.zeros((n + 1, n + 1) + np.shape(th), np.result_type(th, float))
    P[0, 0] = 1/np.sqrt(4*np.pi)
    for m in range(1, n + 1):
        P[m, m] = -np.sqrt((2*m + 1)/(2*m))*s*P[m - 1, m - 1]
    for m in range(n):
        P[m + 1, m] = np.sqrt(2*m + 3)*c*P[m, m]
        for l in range(m + 2, n + 1):
            a = np.sqrt((4*l*l - 1)/(l*l - m*m))
            b = np.sqrt(((l - 1)**2 - m*m)/(4*(l - 1)**2 - 1))
            P[l, m] = a*(c*P[l - 1, m] - b*P[l - 2, m])
    return P[n]


def angular(n, th, ph):
    """Y (2n+1, P), X (2n+1, P, 3) for m = -n..n at directions th, ph (P,)."""
    h = 1e-30
    P = _legendre(n, th + 1j*h)
    Pv, dP = P.real, P.imag/h                                   # complex step: d/d th
    m = np.arange(-n, n + 1)[:, None]
    sg = np.where(m < 0, (-1.0)**np.abs(m), 1.0)                # Y_{n,-m} = (-1)^m conj(Y_nm)
    e = np.exp(1j*m*ph[None])
    Y, dY = sg*Pv[np.abs(m[:, 0])]*e, sg*dP[np.abs(m[:, 0])]*e
    st, ct, sp, cp = np.sin(th), np.cos(th), np.sin(ph), np.cos(ph)
    the = np.stack([ct*cp, ct*sp, -st], -1)
    phe = np.stack([-sp, cp, 0*th], -1)
    X = (-m[..., None]*Y[..., None]/st[None, :, None]*the - 1j*dY[..., None]*phe)/np.sqrt(n*(n + 1))
    return Y, X


def _sph(r):
    r = np.atleast_2d(np.asarray(r, float))
    R = np.linalg.norm(r, axis=1)
    return R, np.arccos(np.clip(r[:, 2]/R, -1, 1)), np.arctan2(r[:, 1], r[:, 0]), r/R[:, None]


class Coated:
    """Exact fields of current element Il p at r0 (a < |r0| < b) in the coated sphere."""

    def __init__(self, k0, a, b, med1, med2, med3, r0, p, Il=1.0, nmax=None):
        self.k0, self.a, self.b = k0, a, b
        (k1, e1), (k2, e2), (k3, e3) = (medium(k0, *m) for m in (med1, med2, med3))
        self.k, self.eta = (k1, k2, k3), (e1, e2, e3)
        self.r0, self.p, self.Il = np.asarray(r0, float), np.asarray(p, float), Il
        R0, th0, ph0, u0 = _sph(self.r0)
        R0 = R0[0]
        assert a < R0 < b
        kmax = max(abs(k1)*b, abs(k2)*b, abs(k3)*a)
        self.nmax = nmax or int(kmax + 4*kmax**(1/3) + 25)
        self.coef = []                                    # per n: (alpha, beta, gamma, delta, Tc1, Td1) arrays over m
        x3, x2, y2, y1, z0 = k3*a, k2*a, k2*b, k1*b, k2*R0
        for n in range(1, self.nmax + 1):
            j3, Dj3, _, _ = _rad(n, x3)
            j2a, Dj2a, h2a, Dh2a = _rad(n, x2)
            j2b, Dj2b, h2b, Dh2b = _rad(n, y2)
            _, _, h1b, Dh1b = _rad(n, y1)
            jr, Djr, hr, Dhr = (_c(v) for v in _rad(n, z0))
            E1, E2, E3 = (mp.mpc(e) for e in (e1, e2, e3))
            te = mp.matrix([[j3, -j2a, -h2a, 0], [Dj3/E3, -Dj2a/E2, -Dh2a/E2, 0],
                            [0, j2b, h2b, -h1b], [0, Dj2b/E2, Dh2b/E2, -Dh1b/E1]])
            tm = mp.matrix([[Dj3, -Dj2a, -Dh2a, 0], [j3/E3, -j2a/E2, -h2a/E2, 0],
                            [0, Dj2b, Dh2b, -Dh1b], [0, j2b/E2, h2b/E2, -h1b/E1]])
            # unknowns (core, coating j, coating h, exterior); rhs columns: unit alpha, unit gamma
            Ta = _solve(te, mp.matrix([j2a, Dj2a/E2, 0, 0]))
            Tg = _solve(te, mp.matrix([0, 0, -h2b, -Dh2b/E2]))
            Ua = _solve(tm, mp.matrix([Dj2a, j2a/E2, 0, 0]))
            Ug = _solve(tm, mp.matrix([0, 0, -Dh2b, -h2b/E2]))
            Y, X = angular(n, th0, ph0)
            Y, X = Y[:, 0].conj(), X[:, 0].conj()            # ~: conjugated angular parts
            rxX = np.cross(u0[0], X)
            s = -k2**2*e2*Il
            pM = X @ self.p
            pNj = -1j*np.sqrt(n*(n + 1))*jr/z0*Y*(u0[0] @ self.p) + Djr*(rxX @ self.p)
            pNh = -1j*np.sqrt(n*(n + 1))*hr/z0*Y*(u0[0] @ self.p) + Dhr*(rxX @ self.p)
            al, ga = s*hr*pM, s*jr*pM
            be, de = s*pNh, s*pNj
            self.rad0 = getattr(self, 'rad0', []) + [(jr, Djr, hr, Dhr)]
            T = [[_c(v) for v in col] for col in (Ta, Tg, Ua, Ug)]
            self.coef.append(dict(al=al, be=be, ga=ga, de=de, Ta=T[0], Tg=T[1], Ua=T[2], Ug=T[3]))

    def far(self, rhat):
        """E far pattern (P, 3): E = F e^{i k1 r}/r."""
        R, th, ph, u = _sph(rhat)
        k1 = self.k[0]
        F = np.zeros((len(th), 3), complex)
        for n, c in enumerate(self.coef, 1):
            Y, X = angular(n, th, ph)
            c1 = c['Ta'][3]*c['al'] + c['Tg'][3]*c['ga']
            d1 = c['Ua'][3]*c['be'] + c['Ug'][3]*c['de']
            F += ((-1j)**(n + 1)*np.einsum('m,mpc->pc', c1, X)
                  + (-1j)**n*np.cross(u, np.einsum('m,mpc->pc', d1, X)))/k1
        return F

    def reflected_at_source(self):
        """Field at r0 of the waves in the coating other than the primary one (power check)."""
        R0, th, ph, u = _sph(self.r0)
        z0 = self.k[1]*R0[0]
        E = np.zeros(3, complex)
        for n, (c, (jr, Djr, hr, Dhr)) in enumerate(zip(self.coef, self.rad0), 1):
            Y, X = angular(n, th, ph)
            Y, X = Y[:, 0], X[:, 0]
            a2 = c['Ta'][1]*c['al'] + c['Tg'][1]*c['ga']
            c2 = c['Ta'][2]*c['al'] + c['Tg'][2]*c['ga']
            b2 = c['Ua'][1]*c['be'] + c['Ug'][1]*c['de']
            d2 = c['Ua'][2]*c['be'] + c['Ug'][2]*c['de']
            rxX = np.cross(u[0], X)
            q = 1j*np.sqrt(n*(n + 1))/z0*Y[:, None]*u[0]
            E += (a2*jr + c2*hr) @ X + (b2*jr + d2*hr) @ q + (b2*Djr + d2*Dhr) @ rxX
        return E

    def power(self):
        """Power delivered by the element and power radiated to infinity."""
        k, eta = self.k[1], self.eta[1]
        P0 = (eta*k**2).real*abs(self.Il)**2*(self.p @ self.p)/(12*np.pi)
        Ps = -0.5*(np.conj(self.Il)*self.p @ self.reflected_at_source()).real
        d, w = directions(self.nmax + 2, 2*self.nmax + 4)
        F = self.far(d)
        return P0 + Ps, (w @ np.sum(abs(F)**2, 1))/(2*self.eta[0].real)

    def free_far(self, rhat):
        """Far pattern of the element alone in medium 2 (check)."""
        u = _sph(rhat)[3]
        k, eta = self.k[1], self.eta[1]
        pt = self.p - u*(u @ self.p)[:, None]
        return 1j*k*eta*self.Il/(4*np.pi)*pt*np.exp(-1j*k*(u @ self.r0))[:, None]

    def incident(self, r):
        """E, H (P, 3) of the element alone in medium 2 at points r."""
        k, eta = self.k[1], self.eta[1]
        d = np.atleast_2d(r) - self.r0
        R = np.linalg.norm(d, axis=1)[:, None]
        u = d/R
        g = np.exp(1j*k*R)/(4*np.pi*R)
        pu = u @ self.p
        E = 1j*k*eta*self.Il*g*((1 + 1j/(k*R) - 1/(k*R)**2)*self.p
                                 - (1 + 3j/(k*R) - 3/(k*R)**2)*pu[:, None]*u)
        H = self.Il*g*(1j*k - 1/R)*np.cross(u, self.p)
        return E, H


def directions(nth=24, nph=48):
    """Gauss-Legendre x uniform grid: unit vectors (P, 3), weights (P,) summing to 4 pi."""
    x, w = np.polynomial.legendre.leggauss(nth)
    th = np.arccos(x)
    ph = 2*np.pi*np.arange(nph)/nph
    T, P = np.meshgrid(th, ph, indexing='ij')
    W = np.repeat(w, nph)*2*np.pi/nph
    T, P = T.ravel(), P.ravel()
    return np.stack([np.sin(T)*np.cos(P), np.sin(T)*np.sin(P), np.cos(T)], 1), W


def selftest():
    """Free-space limit and power balance (lossless media); returns the largest relative error."""
    d, _ = directions(16, 32)
    m = (2 + 0.1j, 1.5 + 0.05j)
    errs = []
    for p in ([0, 0, 1.0], [1.0, 0, 0], [0.3, 0.5, 0.8]):
        c = Coated(1.0, 1.0, 1.04, m, m, m, [1.02, 0, 0], p)
        F, G = c.far(d), c.free_far(d)
        errs.append(np.abs(F - G).max()/np.abs(G).max())
        P, Q = Coated(1.3, 1.0, 1.04, (1, 1), (3, 1), (4, 2.5), [1.02, 0, 0], p).power()
        errs.append(abs(P/Q - 1))
    return max(errs)


if __name__ == '__main__':
    e = selftest()
    print(f'coated series self-test: largest relative error {e:.1e}')
    raise SystemExit(int(e > 1e-10))
