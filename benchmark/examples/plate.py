"""PEAKMOM tutorial: bistatic RCS of a 1 x 1 wavelength PEC plate, RWG Galerkin EFIE (e^{-iwt}).
Run: python3 plate.py [out.txt] (from the checkout, after pip install ., or with
PYTHONPATH=<prefix>/lib).
Prints 3 lines; the first: sigma( 0 deg) =  10.2295 dB."""
import os
import sys

import numpy as np

try:
    import peakmom as pm
except ImportError:                                  # not installed: the copy in the checkout
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, os.pardir, 'kernel'))
    import peakmom as pm

ETA, K, N = 376.730313668, 2*np.pi, 8

# 1. Mesh: the caller's; the library sees each triangle as 3 x 3 vertex coordinates.
x = np.linspace(0.0, 1.0, N + 1)
nodes = np.array([(a, b, 0.0) for b in x for a in x])
i = np.array([r*(N + 1) + c for r in range(N) for c in range(N)])
tri = np.concatenate([np.stack([i, i + 1, i + N + 2], 1), np.stack([i, i + N + 2, i + N + 1], 1)])
verts, nt = nodes[tri], len(tri)                                          # verts (nt, 3, 3)

# 2. RWG unknowns: unknown n is +1, -1 at the two half functions of interior edge n; dof[t, a] = n,
# sign[t, a] = +1, -1 (0: no unknown).
first, dof, sign, n = {}, np.zeros((nt, 3), int), np.zeros((nt, 3)), 0
for t, a in np.ndindex(nt, 3):
    edge = frozenset(tri[t, [(a + 1) % 3, (a + 2) % 3]])
    if edge in first:
        dof[first[edge]], sign[first[edge]], dof[t, a], sign[t, a], n = n, 1, n, -1, n + 1
    first.setdefault(edge, (t, a))

# 3-4. Row t of pair blocks L[s, a, b] of the half functions, added into Z = eta T L T^T: memory Z and one row.
Z = np.zeros((n, n), complex)
for t, vt in enumerate(verts):
    L = np.array([pm.tested_pair(vt, vs, K)['L'] for vs in verts])
    np.add.at(Z, (dof[t][None, :, None], dof[:, None, :]), ETA*sign[t][None, :, None]*sign[:, None, :]*L)


# 5. Excitation: <f, u exp(ik d.r)> per unknown, from the plane-wave moments.
def tested_wave(u, d):
    out = np.zeros((n, len(d)), complex)
    for t, v in enumerate(verts):
        P = pm.pw_moments(v, K, d)                                        # P[i, j]
        np.add.at(out, dof[t], sign[t][:, None]*np.einsum('ic,cja,ij->ai', u, pm.rwg(v), P))
    return out


def solve(Z, b):
    """Z x = b in place of Z and b: Gaussian elimination with partial pivoting, one column at a time."""
    for i in range(len(b)):
        p = i + np.argmax(np.abs(Z[i:, i]))
        Z[[i, p]], b[[i, p]] = Z[[p, i]], b[[p, i]]
        f = Z[i + 1:, i]/Z[i, i]
        for j in range(i, len(b)):
            Z[i + 1:, j] -= f*Z[i, j]
        b[i + 1:] -= f*b[i]
    for i in reversed(range(len(b))):
        b[i] = (b[i] - Z[i, i + 1:] @ b[i + 1:])/Z[i, i]
    return b


current = solve(Z, tested_wave(np.array([[1.0, 0, 0]]), np.array([[0, 0, -1.0]]))[:, 0])

# 6. RCS: far field from the step-5 moments at d = -r; sigma/lambda^2 of E_theta in the cut phi = 0.
theta = np.radians(np.arange(-90.0, 91.0))
rhat = np.stack([np.sin(theta), 0*theta, np.cos(theta)], 1)
that = np.stack([np.cos(theta), 0*theta, -np.sin(theta)], 1)
far = 1j*K*ETA/(4*np.pi)*(current @ tested_wave(that, -rhat))
sigma = 10*np.log10(4*np.pi*np.abs(far)**2)
for deg in (0, 30, 60):
    print(f'sigma({deg:2d} deg) = {sigma[90 + deg]:8.4f} dB')
if len(sys.argv) > 1:
    np.savetxt(sys.argv[1], np.column_stack([np.degrees(theta), sigma]), fmt='%.1f %.4f')
