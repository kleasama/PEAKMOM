"""PEC scattering on a mesh of quadratic triangles with the PEAKMOM pair classes.  e^{-iwt}.

E^inc = x e^{ikz}, H^inc = y e^{ikz}/eta.  Kernel blocks L, nL, K, nK: Table 12.2.
EFIE: ik eta L I = -<f, E^inc>.  MFIE: (G/2 + nK) I = -<n x f, H^inc>.  CFIE: alpha EFIE + (1 - alpha) eta MFIE.
self, edge, vertex: touch.py.  near: near.py.  far: product rule.  Orders: orders.py.
"""
import numpy as np

import orders
from callbacks import pw_moments
from near import _tested, near_blocks
from quad import tri_rule
from touch import touch_blocks

ETA = 376.730313668


CLASSES = ('far', 'vertex', 'edge', 'self', 'near')            # code 1, 2, 3: shared vertices


def classify(mesh, far_ratio=orders.FAR_RATIO, samples=4):
    """Class code (nt, nt) and distance r = gap / larger diameter (nt, nt), as handbook Algorithm 5.1.
    The gap is the least distance between (samples + 1)(samples + 2)/2 points of each triangle."""
    nt = mesh.nt
    c = mesh.V.mean(1)
    rad = np.linalg.norm(mesh.V - c[:, None], axis=2).max(1)
    diam = np.linalg.norm(mesh.V[:, :, None] - mesh.V[:, None], axis=-1).max((1, 2))
    dmax = np.maximum(diam[:, None], diam[None])
    r = (np.linalg.norm(c[:, None] - c[None], axis=2) - rad[:, None] - rad[None])/dmax
    g = np.array([(i/samples, j/samples) for i in range(samples + 1) for j in range(samples + 1 - i)])
    S = mesh.y(np.arange(nt), g)
    for t, s in np.argwhere(r < 4):                             # sphere gap small: sampled gap
        r[t, s] = np.sqrt(((S[t][:, None] - S[s][None])**2).sum(2).min())/dmax[t, s]
    code = np.where(r < far_ratio, 4, 0)
    shared = (mesh.T[:, None, :, None] == mesh.T[None, :, None, :]).sum((2, 3))
    code[shared > 0] = shared[shared > 0]
    return code, r


def far_blocks(space, k, pairs, ops, n):
    """Product rule n x n on both triangles for the pairs (np, 2): dict op -> (np, nbf, nbf).
    The source sums are the potentials at the test points, as in near.potentials."""
    mesh, nbf = space.mesh, space.nbf
    xq, wq = tri_rule(n)
    q = len(wq)
    W = space.weights(xq, wq)
    Wn = space.weights(xq, wq, rotated=True) if {'nL', 'nK'} & set(ops) else None
    Y = mesh.y(np.arange(mesh.nt), xq)
    out = {op: np.zeros((len(pairs), nbf, nbf), complex) for op in ops}
    chunk = max(1, int(2e6/(q*q)))
    for b0 in range(0, len(pairs), chunk):
        t, s = pairs[b0:b0 + chunk].T
        b = len(t)
        x = Y[t][:, :, None]                                    # (b, q, 1, 3)
        R = np.linalg.norm(x - Y[s][:, None], axis=-1)          # (b, q, q)
        e = np.exp(1j*k*R)/(4*np.pi)
        sums = lambda kernel, table: np.matmul(kernel, table.reshape(b, q, -1)).reshape(b, q, nbf, -1)
        P = sums(e/R, W[s])
        pot = [P[..., :3], P[..., 3], None, None]
        if {'nL', 'K', 'nK'} & set(ops):
            kappa = (1j*k*R - 1)*e/R**3                         # grad g = -kappa (y - x)
            S0 = sums(kappa, W[s])
            S1 = sums(kappa, Y[s][:, :, None, :, None]*W[s][:, :, :, None, :])      # S1[..., 4 d + e]
            pot[2] = -(S1[..., 3::4] - x*S0[..., 3:])
            yxf = np.stack([S1[..., 6] - S1[..., 9], S1[..., 8] - S1[..., 2], S1[..., 1] - S1[..., 4]], -1)
            pot[3] = -(yxf - np.cross(x, S0[..., :3]))
        for op, z in _tested(ops, k, W[t], Wn[t] if Wn is not None else None, pot).items():
            out[op][b0:b0 + chunk] = z
    return out


def pair_blocks(space, k, pairs, cls, ops, o):
    """Blocks of pairs of one class with the orders o (orders.frozen)."""
    if cls == 'far':
        return far_blocks(space, k, pairs, ops, o['far'])
    if cls == 'near':
        return near_blocks(space, k, pairs, ops, o['Q'], o['outer'], o['rem'], sinh=True)
    return touch_blocks(space, k, pairs, ops, o['touch'])


def operators(space, k, ops=('L',), table=orders.frozen):
    """Matrices (N, N) of the kernel blocks: dict op -> matrix.  table(class, kd, r, p): orders."""
    mesh, nbf, nt = space.mesh, space.nbf, space.mesh.nt
    code, r = classify(mesh)
    diam = np.linalg.norm(mesh.V[:, :, None] - mesh.V[:, None], axis=-1).max((1, 2))
    groups = {}                                                 # same class and orders: one batch
    for t in range(nt):
        for s in range(nt):
            cls = CLASSES[code[t, s]]
            o = table(cls, abs(k)*max(diam[t], diam[s]), r[t, s], space.p)
            groups.setdefault((cls, repr(sorted(o.items()))), (o, []))[1].append((t, s))
    Z = {op: np.zeros((nt, nbf, nt, nbf), complex) for op in ops}
    for (cls, _), (o, pairs) in groups.items():
        pairs = np.array(pairs)
        for op, B in pair_blocks(space, k, pairs, cls, ops, o).items():
            Z[op][pairs[:, 0], :, pairs[:, 1], :] = B
    return {op: space.P.T @ z.reshape(nt*nbf, nt*nbf) @ space.P for op, z in Z.items()}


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


def excitation(space, k, rotated=False):
    """<f, x e^{ikz}>, or with rotated <n x f, y e^{ikz}>."""
    P = pw_moments(space, k, np.array([[0, 0, 1.0]]), rotated)
    return space.P.T @ P[:, :, 0, 1 if rotated else 0].ravel()


def far_field(space, k, I, rhat, uhat):
    """u . F(r) of the scattered field E = F e^{ikr}/r, for directions rhat (nd, 3), polarisations uhat."""
    N = np.einsum('tadc,dc->tad', pw_moments(space, k, -rhat), uhat).reshape(-1, len(rhat))
    return 1j*k*ETA/(4*np.pi)*((space.P.T @ N).T @ I)


def solve(space, k, equation='EFIE', alpha=0.5, table=orders.frozen):
    """Surface current coefficients I (N,)."""
    if equation == 'EFIE':
        return np.linalg.solve(1j*k*ETA*operators(space, k, ('L',), table)['L'], -excitation(space, k))
    mfie = lambda Z: (gram(space)/2 + Z['nK'], -excitation(space, k, rotated=True)/ETA)
    if equation == 'MFIE':
        return np.linalg.solve(*mfie(operators(space, k, ('nK',), table)))
    Z = operators(space, k, ('L', 'nK'), table)
    M, h = mfie(Z)
    return np.linalg.solve(alpha*1j*k*ETA*Z['L'] + (1 - alpha)*ETA*M, -alpha*excitation(space, k) + (1 - alpha)*ETA*h)
