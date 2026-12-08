"""PEC EFIE on a mesh of quadratic triangles with the PEAKMOM pair classes.  e^{-iwt}.

Z = ik eta [<f, g f'> - <div f, g div f'>/k^2],  Z I = -<f, E^inc>,  E^inc = x e^{ikz}.
self, edge, vertex: touch.py.  near: near.py.  far: product rule.
"""
import numpy as np

from near import near_blocks
from quad import tri_rule
from touch import touch_blocks

ETA = 376.730313668


def classify(mesh, near_ratio=1.5):
    """Pairs (t, s) that are not far: centroid distance < near_ratio (R_t + R_s).  Returns the far mask
    (nt, nt), the pairs (np, 2) sorted by t, and their touching flag."""
    c = mesh.V.mean(1)
    rad = np.linalg.norm(mesh.V - c[:, None], axis=2).max(1)
    dist = np.linalg.norm(c[:, None] - c[None], axis=2)
    close = dist < near_ratio*(rad[:, None] + rad[None])
    pairs = np.argwhere(close)
    touching = np.array([mesh.shared(t, s)[0] > 0 for t, s in pairs])
    return ~close, pairs, touching


def fill(space, k, near_ratio=1.5, n_far=4, n_touch=(8, 8, 10), Q=1, n_outer=8, n_rem=8):
    """Impedance matrix (N, N)."""
    mesh, nbf, nt = space.mesh, space.nbf, space.mesh.nt
    far, pairs, touching = classify(mesh, near_ratio)
    blocks = np.zeros((len(pairs), nbf, nbf), complex)
    blocks[touching] = touch_blocks(space, k, pairs[touching], n_touch)
    blocks[~touching] = near_blocks(space, k, pairs[~touching], Q, n_outer, n_rem)
    xq, wq = tri_rule(n_far)
    q = len(wq)
    W = space.weights(xq, wq)
    Ws = (W*np.array([1, 1, 1, -1/k**2])).reshape(nt, q, 4*nbf)
    X = mesh.y(np.arange(nt), xq).reshape(-1, 3)
    start = np.searchsorted(pairs[:, 0], np.arange(nt + 1))
    Z = np.zeros((space.N, space.N), complex)
    rows = max(1, int(4e7/(nt*q*nbf*4)))
    for i0 in range(0, nt, rows):
        ii = np.arange(i0, min(i0 + rows, nt))
        m = len(ii)
        R = np.linalg.norm(X[i0*q:(i0 + m)*q, None] - X[None], axis=-1)
        g = (np.exp(1j*k*R)/(4*np.pi*np.where(R > 0, R, 1))).reshape(m, q, nt, q)*far[ii][:, None, :, None]
        F = np.matmul(g.reshape(m*q, nt, q).transpose(1, 0, 2), Ws)                  # source sums
        F = F.reshape(nt, m, q, nbf, 4).transpose(1, 2, 4, 0, 3).reshape(m, q*4, nt*nbf)
        Zt = np.matmul(W[ii].transpose(0, 2, 1, 3).reshape(m, nbf, q*4), F).reshape(m, nbf, nt, nbf)
        for j, t in enumerate(ii):
            pr = slice(start[t], start[t + 1])
            Zt[j, :, pairs[pr, 1], :] += blocks[pr]
        Z += space.P[i0*nbf:(i0 + m)*nbf].T @ (Zt.reshape(m*nbf, nt*nbf) @ space.P)
    return 1j*k*ETA*Z


def excitation(space, k, n=10):
    """V = <f, x e^{ikz}>."""
    xq, wq = tri_rule(n)
    W = space.weights(xq, wq)
    X = space.mesh.y(np.arange(space.mesh.nt), xq)
    return space.P.T @ np.einsum('tna,tn->ta', W[..., 0], np.exp(1j*k*X[..., 2])).ravel()


def far_field(space, k, I, rhat, uhat, n=10):
    """u . F(r) of the scattered field E = F e^{ikr}/r, for directions rhat (nd, 3), polarisations uhat."""
    xq, wq = tri_rule(n)
    W = space.weights(xq, wq)[..., :3]
    X = space.mesh.y(np.arange(space.mesh.nt), xq)
    phase = np.exp(-1j*k*np.einsum('tnc,dc->tnd', X, rhat))
    N = np.einsum('tnac,tnd,dc->tad', W, phase, uhat).reshape(-1, len(rhat))
    return 1j*k*ETA/(4*np.pi)*((space.P.T @ N).T @ I)


def solve(space, k, **orders):
    """Surface current coefficients I (N,)."""
    return np.linalg.solve(fill(space, k, **orders), -excitation(space, k))
