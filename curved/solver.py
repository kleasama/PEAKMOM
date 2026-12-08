"""PEC scattering on a mesh of quadratic triangles with the PEAKMOM pair classes.  e^{-iwt}.

E^inc = x e^{ikz}, H^inc = y e^{ikz}/eta.  Kernel blocks L, nL, K, nK: Table 12.2.
EFIE: ik eta L I = -<f, E^inc>.  MFIE: (G/2 + nK) I = -<n x f, H^inc>.  CFIE: alpha EFIE + (1 - alpha) eta MFIE.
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


def far_blocks(space, k, ii, ops, n_far, far):
    """Product rule for the test triangles ii against all triangles, zero where `far` is false:
    dict op -> (m, nbf, nt, nbf).  The source sums are potentials at the test points, as in near.potentials."""
    mesh, nbf, nt = space.mesh, space.nbf, space.mesh.nt
    xq, wq = tri_rule(n_far)
    q, m = len(wq), len(ii)
    W = space.weights(xq, wq)
    Y = mesh.y(np.arange(nt), xq)
    X = Y[ii].reshape(m*q, 3)
    R = np.linalg.norm(X[None, :, None] - Y[:, None], axis=-1)   # (nt, m q, q)
    mask = np.repeat(far[ii].T, q, axis=1)[:, :, None]
    e = np.exp(1j*k*R)/(4*np.pi)*mask
    R = np.where(mask, R, 1.0)
    sums = lambda kernel, table: np.matmul(kernel, table.reshape(nt, q, -1)).reshape(nt, m, q, nbf, -1)
    test = lambda Wt, V: np.einsum('xqbc,sxqac->xbsa', Wt, V, optimize=True)
    out = {}
    if {'L', 'nL'} & set(ops):
        P = sums(e/R, W)
        A = P[..., :3]
    if 'L' in ops:
        out['L'] = test(W[ii][..., :3], A) - test(W[ii][..., 3:], P[..., 3:])/k**2
    if {'nL', 'K', 'nK'} & set(ops):
        kappa = (1j*k*R - 1)*e/R**3                              # grad g = -kappa (y - x)
        Wn = space.weights(xq, wq, rotated=True)[ii]
        x = Y[ii][None, :, :, None]
        S0, S1 = sums(kappa, W), sums(kappa, Y[:, :, None, :, None]*W[:, :, :, None, :])   # S1[..., 4 d + e]
        if 'nL' in ops:
            dPhi = -(S1[..., 3::4] - x*S0[..., 3:])
            out['nL'] = test(Wn, A + dPhi/k**2)
        if {'K', 'nK'} & set(ops):
            yxf = np.stack([S1[..., 4*1 + 2] - S1[..., 4*2 + 1], S1[..., 4*2 + 0] - S1[..., 4*0 + 2],
                            S1[..., 4*0 + 1] - S1[..., 4*1 + 0]], -1)
            C = -(yxf - np.cross(x, S0[..., :3]))
            if 'K' in ops:
                out['K'] = test(W[ii][..., :3], C)
            if 'nK' in ops:
                out['nK'] = test(Wn, C)
    return out


def operators(space, k, ops=('L',), near_ratio=1.5, n_far=4, n_touch=(8, 8, 10), Q=(1, 2), n_outer=8, n_rem=(8, 8)):
    """Matrices (N, N) of the kernel blocks: dict op -> matrix."""
    mesh, nbf, nt = space.mesh, space.nbf, space.mesh.nt
    far, pairs, touching = classify(mesh, near_ratio)
    tb = touch_blocks(space, k, pairs[touching], ops, n_touch)
    nb = near_blocks(space, k, pairs[~touching], ops, Q, n_outer, n_rem)
    start = np.searchsorted(pairs[:, 0], np.arange(nt + 1))
    Z = {op: np.zeros((space.N, space.N), complex) for op in ops}
    rows = max(1, int(4e7/(nt*len(tri_rule(n_far)[1])*nbf*16)))
    for i0 in range(0, nt, rows):
        ii = np.arange(i0, min(i0 + rows, nt))
        fb = far_blocks(space, k, ii, ops, n_far, far)
        for op in ops:
            blocks = np.zeros((len(pairs), nbf, nbf), complex)
            blocks[touching], blocks[~touching] = tb[op], nb[op]
            Zt = fb[op]
            for j, t in enumerate(ii):
                pr = slice(start[t], start[t + 1])
                Zt[j, :, pairs[pr, 1], :] += blocks[pr]
            Z[op] += space.P[i0*nbf:(i0 + len(ii))*nbf].T @ (Zt.reshape(len(ii)*nbf, nt*nbf) @ space.P)
    return Z


def gram(space, n=8):
    """G = <f, f'> (N, N).  The integrand (J fh).(J fh')/det is not a polynomial on a curved triangle."""
    mesh, nt, nbf = space.mesh, space.mesh.nt, space.nbf
    xq, wq = tri_rule(n)
    W = space.weights(xq, np.ones(len(wq)))[..., :3]
    J1, J2 = mesh.tangents(np.repeat(np.arange(nt), len(xq)), np.tile(xq, (nt, 1)))
    det = np.linalg.norm(np.cross(J1, J2), axis=1).reshape(nt, -1)
    G = np.einsum('tnac,tn,tnbc->tab', W, wq/det, W)
    full = np.zeros((nt*nbf, nt*nbf))
    for t in range(nt):
        full[t*nbf:(t + 1)*nbf, t*nbf:(t + 1)*nbf] = G[t]
    return space.P.T @ full @ space.P


def excitation(space, k, n=10, rotated=False):
    """<f, x e^{ikz}>, or with rotated <n x f, y e^{ikz}>."""
    xq, wq = tri_rule(n)
    W = space.weights(xq, wq, rotated)
    X = space.mesh.y(np.arange(space.mesh.nt), xq)
    return space.P.T @ np.einsum('tna,tn->ta', W[..., 1 if rotated else 0], np.exp(1j*k*X[..., 2])).ravel()


def far_field(space, k, I, rhat, uhat, n=10):
    """u . F(r) of the scattered field E = F e^{ikr}/r, for directions rhat (nd, 3), polarisations uhat."""
    xq, wq = tri_rule(n)
    W = space.weights(xq, wq)[..., :3]
    X = space.mesh.y(np.arange(space.mesh.nt), xq)
    phase = np.exp(-1j*k*np.einsum('tnc,dc->tnd', X, rhat))
    N = np.einsum('tnac,tnd,dc->tad', W, phase, uhat).reshape(-1, len(rhat))
    return 1j*k*ETA/(4*np.pi)*((space.P.T @ N).T @ I)


def solve(space, k, equation='EFIE', alpha=0.5, **orders):
    """Surface current coefficients I (N,)."""
    if equation == 'EFIE':
        return np.linalg.solve(1j*k*ETA*operators(space, k, ('L',), **orders)['L'], -excitation(space, k))
    mfie = lambda Z: (gram(space)/2 + Z['nK'], -excitation(space, k, rotated=True)/ETA)
    if equation == 'MFIE':
        return np.linalg.solve(*mfie(operators(space, k, ('nK',), **orders)))
    Z = operators(space, k, ('L', 'nK'), **orders)
    M, h = mfie(Z)
    return np.linalg.solve(alpha*1j*k*ETA*Z['L'] + (1 - alpha)*ETA*M, -alpha*excitation(space, k) + (1 - alpha)*ETA*h)
