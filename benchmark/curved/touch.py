"""Touching pairs (self, edge, vertex): relative-coordinate rules, eq:cv-touch.  No extraction."""
import numpy as np

import quad
import rotated
from geometry import from_local, monomials


def _test(Ft, kernel, Fs):
    """sum over points and components of Ft kernel Fs: (B, nbf, nbf)."""
    B, q, nbf = Ft.shape[:3]
    return np.matmul((Ft*kernel[:, :, None, None]).reshape(B, q, nbf, -1).transpose(0, 2, 1, 3).reshape(B, nbf, -1),
                     Fs.reshape(B, q, nbf, -1).transpose(0, 1, 3, 2).reshape(B, -1, nbf))


def touch_blocks(space, k, pairs, ops=('L',), n=(8, 8, 10), rot=False):
    """Kernel blocks as near.near_blocks, for pairs with 3, 2 or 1 shared vertices.  n: points per dimension.
    rot: test n x f (exact weights, eq:cv-rot); its n x is -f."""
    mesh = space.mesh
    rt = rotated.Rotated(space) if rot else None
    rules = {3: quad.rule_self(n[0]), 2: quad.rule_edge(n[1]), 1: quad.rule_vertex(n[2])}
    out = {op: np.zeros((len(pairs), space.nbf, space.nbf), complex) for op in ops}
    groups = {}                                                 # same class and local frames: same points
    for i, (t, s) in enumerate(pairs):
        groups.setdefault(mesh.shared(t, s), []).append(i)
    for (shared, order_t, order_s), index in groups.items():
        xl, yl, w = rules[shared]
        xh, yh = from_local(order_t, xl), from_local(order_s, yl)
        Mx, My = monomials(xh, space.p + 1), monomials(yh, space.p + 1)
        index = np.array(index)
        chunk = max(1, int(4e6/(len(w)*space.nbf*4)))
        for b0 in range(0, len(index), chunk):
            ii = index[b0:b0 + chunk]
            t, s = pairs[ii].T
            D = mesh.y(s, yh) - mesh.y(t, xh)
            R = np.linalg.norm(D, axis=2)
            e = np.exp(1j*k*R)/(4*np.pi)
            g, kappa = e/R*w, (1j*k*R - 1)*e/R**3*w             # grad g = -kappa D
            Ft = np.einsum('qm,bmac->bqac', Mx, space.K[t])
            if rot:
                Fr = Ft
                b, div = rt.exact(t, np.broadcast_to(xh, (len(t),) + xh.shape))
                Ft = np.concatenate([b, div[..., None]], -1)
            Fs = np.einsum('qm,bmac->bqac', My, space.K[s])
            if 'L' in ops:
                out['L'][ii] = (_test(Ft[..., :3], g, Fs[..., :3])
                                - _test(Ft[..., 3][..., None], g, Fs[..., 3][..., None])/k**2)
            if not {'nL', 'K', 'nK'} & set(ops):
                continue
            DxF = np.cross(D[:, :, None], Fs[..., :3])
            nFt = -Fr[..., :3] if rot else mesh.rotate(t, xh, Ft[..., :3])
            if 'K' in ops:
                out['K'][ii] = -_test(Ft[..., :3], kappa, DxF)
            if 'nK' in ops:
                out['nK'][ii] = -_test(nFt, kappa, DxF)
            if 'nL' in ops:
                z = _test(nFt, g, Fs[..., :3])
                nD = np.einsum('bqac,bqc->bqa', nFt, D)
                if shared < 3:
                    z -= _test(nD[..., None], kappa, Fs[..., 3][..., None])/k**2
                else:                                           # principal value: mean of (x, y) and (y, x), eq:cv-pv
                    Fy = np.einsum('qm,bmac->bqac', My, space.K[t, ..., :3])
                    nFy = -Fy if rot else mesh.rotate(t, yh, Fy)
                    nDy = np.einsum('bqac,bqc->bqa', nFy, D)
                    divx = np.einsum('qm,bma->bqa', Mx, space.K[s, ..., 3])
                    z -= (_test(nD[..., None], kappa, Fs[..., 3][..., None])
                          - _test(nDy[..., None], kappa, divx[..., None]))/(2*k**2)
                out['nL'][ii] = z
    return out
