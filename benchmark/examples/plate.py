"""PEAKMOM tutorial: bistatic RCS of a 1 x 1 wavelength PEC plate, RWG Galerkin EFIE (e^{-iwt}).
Run: python3 plate.py [out.txt] (pip install . at the repository root, or from the checkout).
Prints sigma( 0 deg) = 10.229 dB."""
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

# 2. RWG unknowns: row n of T is +1, -1 at the two half functions 3 t + a of interior edge n.
first, T = {}, []
for t, a in np.ndindex(nt, 3):
    edge = frozenset(tri[t, [(a + 1) % 3, (a + 2) % 3]])
    if edge in first:
        T.append(np.zeros(3*nt))
        T[-1][[first[edge], 3*t + a]] = 1, -1
    first.setdefault(edge, 3*t + a)
T = np.array(T)

# 3. Pair blocks: L[t, s, a, b] = <f_a, L f_b> for every ordered pair of triangles.
L = np.array([[pm.tested_pair(vt, vs, K)['L'] for vs in verts] for vt in verts])

# 4. System: Z = eta T L T^T; Z I = V (V in step 5).
Z = ETA*T @ L.transpose(0, 2, 1, 3).reshape(3*nt, 3*nt) @ T.T


# 5. Excitation: <f, u exp(ik d.r)> per unknown, from the plane-wave moments.
def tested_wave(u, d):
    half = np.empty((3*nt, len(d)), complex)
    for t, v in enumerate(verts):
        P = pm.pw_moments(v, K, d)                                        # P[i, j]
        half[3*t:3*t + 3] = np.einsum('ic,cja,ij->ai', u, pm.rwg(v), P)
    return T @ half


current = np.linalg.solve(Z, tested_wave(np.array([[1.0, 0, 0]]), np.array([[0, 0, -1.0]]))[:, 0])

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
