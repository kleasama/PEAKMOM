"""Media and layered walls: wavenumber and impedance of a medium, Stack (thin layers by ABCD).  e^{-iwt}."""
import numpy as np

ETA0 = 376.730313668


def medium(k0, eps, mu, sigma=0.0):
    """k (Im >= 0), eta of relative eps, mu and conductivity sigma (S/m; lengths in m): eps + i sigma eta0/k0."""
    eps = complex(eps) + 1j*sigma*ETA0/k0
    m = np.sqrt(eps*complex(mu))
    return k0*(m if m.imag >= 0 else -m), ETA0*np.sqrt(complex(mu)/eps)


class Stack:
    """Thin layers (eps_r, mu_r, sigma S/m, t m), first on the plus side; normal incidence (local) ABCD.
    back: None (two-port, GIBC), 'PEC', or (sigma, mu_r) of a thick conductor (IBC).  No layers and a
    conductor back: Leontovich of the bare metal.  deembed: take the side-b medium out (abcd); None: model
    default (faces yes, interface metal no)."""

    def __init__(self, layers=(), back=None, deembed=None):
        self.layers, self.back, self.deembed = [tuple(L) for L in layers], back, deembed

    def abcd(self, k0, side_b=None):
        """ABCD from side b to side a.  side_b: (eps_r, mu_r) of side b; the sheet takes no room, so side-b
        medium over -T (T: stack thickness) is taken out (mesh on the side-a surface)."""
        A = np.eye(2, dtype=complex)
        lay = self.layers + ([(*side_b, 0.0, -sum(L[3] for L in self.layers))] if side_b is not None else [])
        for eps, mu, sig, t in lay:
            k, eta = medium(k0, eps, mu, sig)
            c, s = np.cos(k*t), np.sin(k*t)
            A = A @ np.array([[c, -1j*eta*s], [-1j*s/eta, c]])
        return A

    def zs(self, k0):
        """Input Zs (ohm) of the layers on the back."""
        (a, b), (c, d) = self.abcd(k0)
        if self.back == 'PEC':
            return b/d
        zb = medium(k0, 1, self.back[1], self.back[0])[1]
        return (a*zb + b)/(c*zb + d)

    def npol(self, k0, side_b=None):
        """Normal-polarisation weights (e, h), each (2, 2), Eq. (npol): delta E_a/ETA0 = grad (e[0] . d)/(i k0),
        delta E_b/ETA0 = -grad (e[1] . d)/(i k0), d = (div J_a, div J_b); delta H likewise with h and m =
        M/ETA0.  e = sum over the layers of int I_x I_y dz/eps: I_a, I_b are the line currents n x H(z) of unit
        J_a, J_b (D_n = div I/(i w); a series source at z reaches side s with the weight I_s: reciprocal); h: the
        dual (line voltage of unit m_a, m_b, mu).  Thin film: I linear.  side_b as in abcd: D_n, B_n of side b
        over -T, on side b only (T/eps_b, T/mu_b).  Conductor back: e[0, 0] = sum t/eps, rest 0 (D_n constant,
        B_n ~ 0); bare metal: 0."""
        out = np.zeros((2, 2, 2), complex)
        if self.back is not None:
            out[0, 0, 0] = sum(t/(eps + 1j*sig*ETA0/k0) for eps, _, sig, t in self.layers)
            return out
        lay = self.layers[::-1]                                            # from side b to side a
        k, eta = np.array([medium(k0, eps, mu, sig) for eps, mu, sig, _ in lay]).T
        t, n = np.array([L[3] for L in lay], float), len(lay)
        ph = np.exp(1j*k*t)
        for o, y, x, xb in ((out[0], eta, k/k0*ETA0/eta, side_b and side_b[0]),
                            (out[1], 1/eta, k/k0*eta/ETA0, side_b and side_b[1])):
            A, b = np.zeros((2*n, 2*n), complex), np.zeros((2*n, 2), complex)   # I = F e^{ikz} + G e^{ik(t - z)}
            A[0, :2], A[-1, -2:], b[0, 1], b[-1, 0] = (1, ph[0]), (ph[-1], 1), -1, 1   # I = -J_b at b, J_a at a
            for l in range(n - 1):                                         # I and y (G - F) continuous
                A[2*l + 1, 2*l:2*l + 4] = ph[l], 1, -1, -ph[l + 1]
                A[2*l + 2, 2*l:2*l + 4] = -y[l]*ph[l], y[l], y[l + 1], -y[l + 1]*ph[l + 1]
            F, G = np.linalg.solve(A, b).reshape(n, 2, 2).transpose(1, 0, 2)    # (n, 2): unit J_a, unit J_b
            q = np.expm1(2j*k*t)/(2j*k)
            S = np.einsum('l,lxy->xy', 1/x, (F[:, :, None]*F[:, None] + G[:, :, None]*G[:, None])*q[:, None, None]
                          + (F[:, :, None]*G[:, None] + G[:, :, None]*F[:, None])*(t*ph)[:, None, None])
            o[:] = [[S[0, 0], S[0, 1]], [-S[0, 1], (t.sum()/xb if xb else 0.0) - S[1, 1]]]
        return out

    def z(self, k0, side_b=None):
        """2 x 2 Z (ohm): E_t of side a, b from the outward currents J_a, J_b; side_b as in abcd.  det ABCD = 1 per
        layer (exact; a d - b c cancels for thick conductors)."""
        (a, b), (c, d) = self.abcd(k0, side_b)
        return np.array([[a, 1], [1, d]])/c
