"""Point and plane-wave callbacks on quadratic triangles, as peakmom_eval_point_moments and
peakmom_eval_pw_moments (handbook Sections 5.6, 5.7).  Frozen orders: orders.py."""
import numpy as np

import orders
from geometry import monomials
from near import potentials
from quad import tri_rule


def rule_potentials(space, s, x, k, n):
    """near.potentials by the product rule n x n: for points far from the triangles."""
    xq, wq = tri_rule(n)
    W = np.einsum('q,qm,bmac->bqac', wq, monomials(xq, space.p + 1), space.K[s])
    D = space.mesh.y(s, xq) - x[:, None]
    R = np.linalg.norm(D, axis=2)
    e = np.exp(1j*k*R)/(4*np.pi)
    P = np.einsum('bq,bqac->bac', e/R, W)
    kD = ((1j*k*R - 1)*e/R**3)[..., None]*D                      # -grad g
    return (P[..., :3], P[..., 3], -np.einsum('bqc,bqa->bac', kD, W[..., 3]),
            -np.einsum('bqac->bac', np.cross(kD[:, :, None], W[..., :3])))


def point_moments(space, s, x, k, samples=6):
    """A = int g f dS (B, nbf, 3), Phi = int g div f dS (B, nbf), grad Phi and C = curl A (B, nbf, 3) of the
    functions of triangles s (B,) at points x (B, 3) off the surface.  Near points: extraction."""
    mesh = space.mesh
    V = mesh.V[s]
    diam = np.linalg.norm(V[:, :, None] - V[:, None], axis=-1).max((1, 2))
    g = np.array([(i/samples, j/samples) for i in range(samples + 1) for j in range(samples + 1 - i)])
    r = np.linalg.norm(mesh.y(s, g) - x[:, None], axis=2).min(1)/diam
    kd = abs(k)*diam
    out = [np.zeros((len(s), space.nbf) + c, complex) for c in ((3,), (), (3,), (3,))]
    keys = [('near', orders.frozen('near', a, 0, space.p)['rem']) if b < orders.FAR_RATIO
            else ('far', orders.frozen('far', a, b, space.p)['far']) for a, b in zip(kd, r)]
    for key in set(keys):
        m = np.array([q == key for q in keys])
        got = (potentials(space, s[m], x[m], k, orders.NEAR_Q, key[1]) if key[0] == 'near'
               else rule_potentials(space, s[m], x[m], k, key[1]))
        for o, v in zip(out, got):
            o[m] = v
    return out


def pw_order(kd):
    """Gauss points per dimension for 8 digits, handbook eq. (6.1)."""
    return int(np.ceil(min(65, 4.75 + 0.26*kd + 0.7*(64*kd)**(1/3))))


def pw_moments(space, k, dirs, rotated=False):
    """P = int f e^{ik d.y} dS (or n x f): (nt, nbf, nd, 3) for unit directions dirs (nd, 3)."""
    mesh = space.mesh
    diam = np.linalg.norm(mesh.V[:, :, None] - mesh.V[:, None], axis=-1).max()
    xq, wq = tri_rule(pw_order(abs(k)*diam) + (space.p + 1)//2)
    W = space.weights(xq, wq, rotated)[..., :3]
    phase = np.exp(1j*k*np.einsum('tqc,dc->tqd', mesh.y(np.arange(mesh.nt), xq), dirs))
    return np.einsum('tqac,tqd->tadc', W, phase)
