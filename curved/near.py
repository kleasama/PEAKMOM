"""Near pairs: singularity extraction with analytic add-back on quadratic triangles (Algorithm 12.1)."""
from collections import namedtuple

import numpy as np

import poly
from geometry import CORNERS, monomial_list, monomials
from quad import tri_rule
from static import StaticMoments

Frame = namedtuple('Frame', 'u0 G rho0 w2 c3 c4')


def _dot(p, q):
    return np.einsum('bc,bc->b', p, q)


def frame(mesh, s, x, steps=1):
    """Expansion of R^2 = |y(u) - x|^2 about u0, eqs. (12.4) to (12.7).  s (B,), x (B, 3).

    u0: flat projection, then `steps` Newton steps.  With rho = u - u0, exactly
    R^2 = w2 + (rho - rho0)^T G (rho - rho0) + c3(rho) + c4(rho);  G is stored as G11, G12, G22.
    """
    H = mesh.hessian(s)
    u = mesh.flat_projection(s, x)
    for it in range(steps + 1):
        J1, J2 = mesh.tangents(s, u)
        d0 = mesh.y(s, u[:, None])[:, 0] - x
        G = np.stack([_dot(J1, J1) + _dot(d0, H[:, 0]), _dot(J1, J2) + _dot(d0, H[:, 1]),
                      _dot(J2, J2) + _dot(d0, H[:, 2])], 1)
        b = np.stack([_dot(J1, d0), _dot(J2, d0)], 1)
        det = G[:, 0]*G[:, 2] - G[:, 1]**2
        step = np.stack([G[:, 2]*b[:, 0] - G[:, 1]*b[:, 1], G[:, 0]*b[:, 1] - G[:, 1]*b[:, 0]], 1)/det[:, None]
        if it < steps:
            u = u - step                                        # Newton step, eq. (12.7)
    w2 = np.maximum(_dot(d0, d0) - _dot(b, step), 1e-300)       # completed square, eq. (12.6)
    B = len(s)
    c3 = np.zeros((4, 4, B))
    c3[3, 0], c3[2, 1] = _dot(J1, H[:, 0]), 2*_dot(J1, H[:, 1]) + _dot(J2, H[:, 0])
    c3[1, 2], c3[0, 3] = _dot(J1, H[:, 2]) + 2*_dot(J2, H[:, 1]), _dot(J2, H[:, 2])
    c4 = np.zeros((5, 5, B))
    c4[4, 0], c4[3, 1] = _dot(H[:, 0], H[:, 0])/4, _dot(H[:, 0], H[:, 1])
    c4[2, 2] = _dot(H[:, 1], H[:, 1]) + _dot(H[:, 0], H[:, 2])/2
    c4[1, 3], c4[0, 4] = _dot(H[:, 1], H[:, 2]), _dot(H[:, 2], H[:, 2])/4
    return Frame(u, G, -step, w2, c3, c4)


def binomial(alpha, j):
    out = 1.0
    for m in range(j):
        out *= (alpha - m)/(m + 1)
    return out


def taylor_terms(c3, c4, k, Q):
    """Numerators N_d of T_Q = sum_d N_d(rho) R0^d for 4 pi g = e^{ikR}/R, eqs. (12.8) to (12.11)."""
    a = {-1: 1.0, 1: -k**2/2, 3: k**4/24, 5: -k**6/720}        # odd powers of R in e^{ikR}/R
    P3, P4 = poly.powers(c3, Q + 1), poly.powers(c4, (Q + 1)//2)
    N = {}
    for n, an in a.items():
        for i in range(Q - n + 1):
            for l in range((Q - n - i)//2 + 1):                 # joint degree n + i + 2l <= Q
                j, d = i + l, n - 2*(i + l)
                term = an*binomial(n/2, j)*binomial(j, i)*poly.mul(P3[i], P4[l])
                N[d] = poly.add(N[d], term) if d in N else term
    return N


def potential_moments(mesh, s, x, k, degree, Q=1, rule=None, steps=1):
    """int over triangle s of u^m e^{ikR}/(4 pi R) du, monomials m of degree <= `degree`, eq. (12.15).

    s (B,), x (B, 3): (B, number of monomials).  rule: fixed rule on the reference triangle for the remainder.
    """
    ps, ws = rule if rule is not None else tri_rule(8)
    f = frame(mesh, s, x, steps)
    N = taylor_terms(f.c3, f.c4, k, Q)
    # Cholesky map s = L^T (rho - rho0), eq. (12.12): R0^2 = w2 + |s|^2
    l11 = np.sqrt(f.G[:, 0])
    l21 = f.G[:, 1]/l11
    l22 = np.sqrt(f.G[:, 2] - l21**2)
    rho1 = poly.linear(f.rho0[:, 0], 1/l11, -l21/(l11*l22))     # rho as polynomials in s
    rho2 = poly.linear(f.rho0[:, 1], 0*l11, 1/l22)
    r = CORNERS[None] - (f.u0 + f.rho0)[:, None]
    image = np.stack([l11[:, None]*r[..., 0] + l21[:, None]*r[..., 1], l22[:, None]*r[..., 1]], 2)
    moments = StaticMoments(image, np.sqrt(f.w2))
    # add-back, eq. (12.13): A[a, b] = int s1^a s2^b T_Q ds / det L
    top = max(P.shape[0] for P in N.values()) - 1
    R1, R2 = poly.powers(rho1, top), poly.powers(rho2, top)
    A = np.zeros((degree + 1, degree + 1, len(s)))
    for d, P in N.items():
        Ps = poly.compose(P, R1, R2)
        for a in range(degree + 1):
            for b in range(degree + 1 - a):
                for a2 in range(Ps.shape[0]):
                    for b2 in range(Ps.shape[1] - a2):
                        A[a, b] += Ps[a2, b2]*moments.M(d, a + a2, b + b2)
    A /= l11*l22
    # weights u^m = (u0 + rho(s))^m as polynomials in s
    u1, u2 = rho1.copy(), rho2.copy()
    u1[0, 0] += f.u0[:, 0]
    u2[0, 0] += f.u0[:, 1]
    U1, U2 = poly.powers(u1, degree), poly.powers(u2, degree)
    out = np.zeros((len(s), len(monomial_list(degree))), complex)
    for m, (i, j) in enumerate(monomial_list(degree)):
        C = poly.mul(U1[i], U2[j])
        out[:, m] = np.einsum('abB,abB->B', C, A[:C.shape[0], :C.shape[1]])
    # remainder (kernel - T_Q) on the fixed rule
    rho = ps[None] - f.u0[:, None]
    R = np.linalg.norm(mesh.y(s, ps) - x[:, None], axis=2)
    q = rho - f.rho0[:, None]
    R0 = np.sqrt(f.w2[:, None] + f.G[:, :1]*q[..., 0]**2 + 2*f.G[:, 1:2]*q[..., 0]*q[..., 1] + f.G[:, 2:]*q[..., 1]**2)
    T = sum(poly.evaluate(P, rho)*R0**d for d, P in N.items())
    out += ((np.exp(1j*k*R)/R - T)*ws) @ monomials(ps, degree)
    return out/(4*np.pi)


def near_blocks(space, k, pairs, Q=1, n_outer=8, n_rem=8):
    """EFIE blocks <f_t, g f_s> - <div f_t, g div f_s>/k^2 for pairs (np, 2): (np, nbf, nbf), eq. (12.3)."""
    mesh = space.mesh
    xo, wo = tri_rule(n_outer)
    Wt = space.weights(xo, wo)
    X = mesh.y(np.arange(mesh.nt), xo)
    rule = tri_rule(n_rem)
    sign = np.array([1, 1, 1, -1/k**2])
    out = np.zeros((len(pairs), space.nbf, space.nbf), complex)
    nq = len(wo)
    chunk = max(1, 20000//nq)
    for b0 in range(0, len(pairs), chunk):
        t, s = pairs[b0:b0 + chunk].T
        pot = potential_moments(mesh, np.repeat(s, nq), X[t].reshape(-1, 3), k, space.p + 1, Q, rule)
        Fs = np.einsum('bom,bmac->boac', pot.reshape(len(t), nq, -1), space.K[s])*sign
        out[b0:b0 + chunk] = np.einsum('boac,bodc->bad', Wt[t], Fs)
    return out
