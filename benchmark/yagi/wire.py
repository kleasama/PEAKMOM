"""Reference for yagi.py, independent of the kernel: parallel thin z wires (x_i, 0), radius a, Galerkin EFIE with
triangle functions, reduced kernel (static part analytic on the same wire), delta gaps at the wire centres.
Lengths in wavelengths (k = 2 pi); e^{-iwt}."""
import numpy as np

ETA0 = 376.730313668
K = 2*np.pi
CHUNK = 32           # test halves per block of z


class Wires:
    """Wires of lengths L at x, radius a, nseg segments each (even: a node at z = 0)."""

    def __init__(self, L, x, a, nseg, nq=8):
        g, w = np.polynomial.legendre.leggauss(nq)
        u, w = (g + 1)/2, w/2
        self.L, self.x, self.a, self.nseg = np.asarray(L, float), np.asarray(x, float), a, nseg
        half = []                                         # per half: wire, z0, z1, rise
        self.centre = []
        for i, l in enumerate(self.L):
            z = np.linspace(-l/2, l/2, nseg + 1)
            self.centre.append(i*(nseg - 1) + nseg//2 - 1)
            for n in range(1, nseg):
                half += [(i, z[n - 1], z[n], 1), (i, z[n], z[n + 1], 0)]
        hw, z0, z1, rise = (np.array(c) for c in zip(*half))
        h = z1 - z0
        self.wire, self.z0, self.z1, self.rise, self.h = hw.astype(int), z0, z1, rise.astype(bool), h
        self.zq = z0[:, None] + u*h[:, None]                       # (H, nq)
        self.f = np.where(self.rise[:, None], u, 1 - u)
        self.d = np.where(self.rise, 1/h, -1/h)
        self.w = w*h[:, None]
        self.N = len(half)//2

    def z(self, k=K):
        """Impedance matrix (N, N), by rows of CHUNK halves (memory)."""
        s = np.concatenate([self._rows(slice(i, i + CHUNK), k) for i in range(0, 2*self.N, CHUNK)])
        return -1j*k*ETA0*s.reshape(self.N, 2, self.N, 2).sum((1, 3))

    def _rows(self, o, k):
        """Moments (Ho, Hs) of the test halves o (slice) and all source halves."""
        a, same, zq, w = self.a, self.wire[o, None] == self.wire[None], self.zq[o], self.w[o]
        d2 = np.where(same, a*a, (self.x[self.wire][o, None] - self.x[self.wire][None])**2)
        R = np.sqrt((zq[:, None, :, None] - self.zq[None, :, None])**2 + d2[:, :, None, None])
        G = (np.exp(1j*k*R) - same[:, :, None, None])/(4*np.pi*R)       # same wire: static part removed
        Af = np.einsum('opts,ps->opt', G*self.w[None, :, None, :], self.f)   # int f_s G ds   (Ho, Hs, nq_t)
        Ad = np.einsum('opts,ps->opt', G*self.w[None, :, None, :], np.ones_like(self.f))*self.d[None, :, None]
        u0 = self.z0[None, :, None] - zq[:, None]                    # (Ho, Hs, nq_t)
        u1 = self.z1[None, :, None] - zq[:, None]
        I0 = (np.arcsinh(u1/a) - np.arcsinh(u0/a))/(4*np.pi)
        I1 = (np.sqrt(u1**2 + a*a) - np.sqrt(u0**2 + a*a))/(4*np.pi)
        h = self.h[None, :, None]
        fz = np.where(self.rise[None, :, None], (-u0*I0 + I1)/h, (u1*I0 - I1)/h)
        Af = Af + same[:, :, None]*fz
        Ad = Ad + same[:, :, None]*self.d[None, :, None]*I0
        return np.einsum('ot,opt->op', w*self.f[o], Af) - np.einsum('ot,opt->op', w*self.d[o, None], Ad)/k**2

    def solve(self, ports, k=K):
        """Port admittance Y (P, P) (1 V at port p, others shorted) and node currents X (N, P)."""
        Z = self.z(k)
        c = np.array(self.centre)[ports]
        B = np.zeros((self.N, len(c)), complex)
        B[c, np.arange(len(c))] = 1
        X = np.linalg.solve(Z, B)
        return X[c], X

    def current(self, I):
        """Node z (N,) and current I (N,) per wire: list of (z, I) with the ends at 0."""
        out, n = [], self.nseg - 1
        for i, l in enumerate(self.L):
            z = np.linspace(-l/2, l/2, self.nseg + 1)
            out.append((z, np.r_[0, I[i*n:(i + 1)*n], 0]))
        return out

    def gain(self, I, rhat, pin, k=K):
        """Gain in the directions rhat (nd, 3) for node currents I (N,), input power pin."""
        rhat = np.atleast_2d(rhat)
        ph = np.exp(-1j*k*(np.outer(rhat[:, 0], self.x[self.wire])[:, :, None]
                           + rhat[:, 2, None, None]*self.zq[None]))           # (nd, H, nq)
        q = (self.f*self.w)[None]*ph                                             # int f e^{-ik r.y} per half
        F = q.sum(2).reshape(len(rhat), self.N, 2).sum(2) @ I                    # z component of int J e^{...}
        U = k**2*ETA0*np.abs(F)**2*(1 - rhat[:, 2]**2)/(32*np.pi**2)
        return 4*np.pi*U/pin
