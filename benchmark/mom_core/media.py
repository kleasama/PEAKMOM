"""Media and layered walls: wavenumber and impedance of a medium, Stack (thin layers by ABCD).  e^{-iwt}."""
import warnings

import numpy as np

ETA0 = 376.730313668


def medium(k0, eps, mu, sigma=0.0):
    """k (Im >= 0), eta of relative eps, mu and conductivity sigma (S/m; lengths in m): eps + i sigma eta0/k0.
    k = k0 sqrt(eps) sqrt(mu), eta = eta0 mu k0/k: real eps, mu < 0 are the limit of small loss."""
    eps, mu = complex(eps) + 1j*sigma*ETA0/k0 + 0j, complex(mu) + 0j            # + 0j: no -0.0
    if min(eps.imag, mu.imag) < 0:
        warnings.warn('gain medium: Im eps or Im mu < 0; loss is Im > 0 for e^{-iwt}', stacklevel=2)
    n = np.sqrt(eps)*np.sqrt(mu)
    n = n if n.imag >= 0 else -n
    return k0*n, ETA0*mu/n


class Stack:
    """Thin layers (eps_r, mu_r, sigma S/m, t m), first on the plus side; normal incidence (local) ABCD.
    back: None (two-port, GIBC), 'PEC', or (sigma, mu_r) of a thick conductor (IBC).  No layers and a
    conductor back: Leontovich of the bare metal.  deembed: take the side-b medium out (abcd); None: model
    default (faces yes, interface metal no)."""

    def __init__(self, layers=(), back=None, deembed=None):
        layers = [tuple(L) for L in layers]
        if any(len(L) != 4 for L in layers):
            raise ValueError('layer: (eps_r, mu_r, sigma S/m, t m)')
        if not (back is None or np.shape(back) == (2,) or isinstance(back, str) and back == 'PEC'):
            raise ValueError("back: None, 'PEC' or (sigma, mu_r)")
        self.layers, self.back, self.deembed = layers, back, deembed

    def _scaled(self, k0, side_b=None):
        """(T, s): ABCD = T e^s from side b to side a; T, e^-s bounded for a layer of any thickness.  side_b:
        (eps_r, mu_r) of side b; the sheet takes no room, so side-b medium over -T (T: stack thickness) is taken
        out (mesh on the side-a surface)."""
        T, s = np.eye(2, dtype=complex), 0j
        lay = self.layers + ([(*side_b, 0.0, -sum(L[3] for L in self.layers))] if side_b is not None else [])
        for eps, mu, sig, t in lay:
            k, eta = medium(k0, eps, mu, sig)
            x = 1j*k*t if (k*t).imag >= 0 else -1j*k*t             # decaying: cos, sin over e^{-x}
            q = np.expm1(2*x)/2
            c, d = 1 + q, -q if (k*t).imag >= 0 else q
            T, s = T @ np.array([[c, eta*d], [d/eta, c]]), s - x
        return T, s

    def abcd(self, k0, side_b=None):
        """ABCD from side b to side a; side_b as in _scaled."""
        T, s = self._scaled(k0, side_b)
        return T*np.exp(s)

    def chain(self, k0, side_b=None):
        """(A, B/ETA0, C ETA0, D, 1) times e^-s: the law without a division, finite for no film (C = 0) and for
        a thick conductor (e^-s = 0)."""
        ((a, b), (c, d)), s = self._scaled(k0, side_b)
        return np.array([a, b/ETA0, c*ETA0, d, np.exp(-s)])

    def zs(self, k0):
        """Input Zs (ohm) of the layers on the back."""
        (a, b), (c, d) = self._scaled(k0)[0]
        zb = self._zback(k0)
        return (a*zb + b)/(c*zb + d)

    def _zback(self, k0):
        """Impedance (ohm) of the back: PEC 0."""
        return 0.0 if self.back == 'PEC' else medium(k0, 1, self.back[1], self.back[0])[1]

    def npol(self, k0, side_b=None):
        """Normal-polarisation weights (e, h), each (2, 2), Eq. (npol): delta E_a/ETA0 = grad (e[0] . d)/(i k0),
        delta E_b/ETA0 = -grad (e[1] . d)/(i k0), d = (div J_a, div J_b); delta H likewise with h and m =
        M/ETA0.  e = sum over the layers of int I_x I_y dz/eps: I_a, I_b are the line currents n x H(z) of unit
        J_a, J_b (D_n = div I/(i w); a series source at z reaches side s with the weight I_s: reciprocal); h: the
        dual (line voltage of unit m_a, m_b, mu).  Thin film: I linear.  side_b as in _scaled: D_n, B_n of side b
        over -T, on side b only (T/eps_b, T/mu_b).  Back: the line ends in its impedance, each side sees the
        stack alone: e = diag(S, -S), h the same; bare metal: 0."""
        out = np.zeros((2, 2, 2), complex)
        if self.back is not None and not self.layers:
            return out
        zb = None if self.back is None else self._zback(k0)
        lay = self.layers[::-1]                                            # from side b to side a
        k, eta = np.array([medium(k0, eps, mu, sig) for eps, mu, sig, _ in lay]).T
        t, n = np.array([L[3] for L in lay], float), len(lay)
        ph = np.exp(1j*k*t)
        for o, y, x, xb, u, v in ((out[0], eta, k/k0*ETA0/eta, side_b and side_b[0], 1, zb),
                                  (out[1], 1/eta, k/k0*eta/ETA0, side_b and side_b[1], zb, 1)):
            A, b = np.zeros((2*n, 2*n), complex), np.zeros((2*n, 2), complex)   # I = F e^{ikz} + G e^{ik(t - z)}
            A[0, :2], A[-1, -2:], b[0, 1], b[-1, 0] = (1, ph[0]), (ph[-1], 1), -1, 1   # I = -J_b at b, J_a at a
            if zb is not None:                                             # u V = v I at the back
                A[0, :2], b[0, 1] = (u*y[0] + v, (v - u*y[0])*ph[0]), 0
            for l in range(n - 1):                                         # I and y (G - F) continuous
                A[2*l + 1, 2*l:2*l + 4] = ph[l], 1, -1, -ph[l + 1]
                A[2*l + 2, 2*l:2*l + 4] = -y[l]*ph[l], y[l], y[l + 1], -y[l + 1]*ph[l + 1]
            F, G = np.linalg.solve(A, b).reshape(n, 2, 2).transpose(1, 0, 2)    # (n, 2): unit J_a, unit J_b
            q = np.expm1(2j*k*t)/(2j*k)
            S = np.einsum('l,lxy->xy', 1/x, (F[:, :, None]*F[:, None] + G[:, :, None]*G[:, None])*q[:, None, None]
                          + (F[:, :, None]*G[:, None] + G[:, :, None]*F[:, None])*(t*ph)[:, None, None])
            if zb is not None:
                o[:] = np.diag([S[0, 0], -S[0, 0]])
                continue
            o[:] = [[S[0, 0], S[0, 1]], [-S[0, 1], (t.sum()/xb if xb else 0.0) - S[1, 1]]]
        return out

    def z(self, k0, side_b=None):
        """2 x 2 Z (ohm): E_t of side a, b from the outward currents J_a, J_b; side_b as in _scaled.  det ABCD = 1
        per layer (exact; a d - b c cancels for thick conductors)."""
        a, _, c, d, e = self.chain(k0, side_b)
        if c == 0:
            raise ValueError('no film: Z is not finite')
        return np.array([[a, e], [e, d]])/c*ETA0
