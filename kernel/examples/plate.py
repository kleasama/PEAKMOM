"""PEAKMOM tutorial: bistatic RCS of a PEC plate of 1 x 1 wavelengths, RWG Galerkin EFIE (e^{-iwt})."""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir))
import peakmom as pm  # noqa: E402

ETA, K, N = 376.730313668, 2*np.pi, 8

# 1. Mesh (the caller's): PEAKMOM only ever sees triangles as 3 x 3 vertex coordinates.
x = np.linspace(0.0, 1.0, N + 1)
nodes = np.array([(a, b, 0.0) for b in x for a in x])
i = np.array([r*(N + 1) + c for r in range(N) for c in range(N)])
tri = np.concatenate([np.stack([i, i + 1, i + N + 2], 1), np.stack([i, i + N + 2, i + N + 1], 1)])
verts, nt = nodes[tri], len(tri)                                          # verts (nt, 3, 3)

# 2. RWG unknowns: row n of T holds +1 and -1 at the two half functions 3 t + a (free vertex a of
#    triangle t) that share interior edge n.
first, T = {}, []
for t, a in np.ndindex(nt, 3):
    edge = frozenset(tri[t, [(a + 1) % 3, (a + 2) % 3]])
    if edge in first:
        T.append(np.zeros(3*nt))
        T[-1][[first[edge], 3*t + a]] = 1, -1
    first.setdefault(edge, 3*t + a)
T = np.array(T)

# 3. Every pair of triangles in one call, on all threads: L[t, s, a, b] = <f_a, L f_b>.
r = pm.tested_blocks(verts, verts, K, ops=pm.L, sym=True, tol=1e-6)
assert not r['status'].any(), f"max est {r['est'].max():.1e}"

# 4. eta Z I = V over the unknowns.
Z = ETA*T @ r['L'].transpose(0, 2, 1, 3).reshape(3*nt, 3*nt) @ T.T


# 5. <f, u exp(ik d.r)> for the unit vectors u[i] and directions d[i], from the plane-wave moments.
def tested_wave(u, d):
    half = np.empty((3*nt, len(d)), complex)
    for t, v in enumerate(verts):
        fk = pm.basis_builtin(pm.RWG, v)['fk']                            # fk[c, j, a] = f_a(p_j).c
        half[3*t:3*t + 3] = np.einsum('ic,cja,ji->ai', u, fk, pm.pw_moments(v, K, d, tol=1e-10)['P'])
    return T @ half


current = np.linalg.solve(Z, tested_wave(np.array([[1.0, 0, 0]]), np.array([[0, 0, -1.0]]))[:, 0])

# 6. sigma/lambda^2 of the theta component in the plane phi = 0: far field from the moments at d = -r.
theta = np.radians(np.arange(-90.0, 91.0))
rhat = np.stack([np.sin(theta), 0*theta, np.cos(theta)], 1)
that = np.stack([np.cos(theta), 0*theta, -np.sin(theta)], 1)
far = 1j*K*ETA/(4*np.pi)*(current @ tested_wave(that, -rhat))
sigma = 10*np.log10(4*np.pi*np.abs(far)**2)
for deg in (0, 30, 60):
    print(f'sigma({deg:2d} deg) = {sigma[90 + deg]:8.4f} dB')
if len(sys.argv) > 1:
    np.savetxt(sys.argv[1], np.column_stack([np.degrees(theta), sigma]), fmt='%.1f %.4f')
