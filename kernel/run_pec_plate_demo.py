"""PEC plate in z = 0 lit by a plane wave: RWG Galerkin EFIE through PEAKMOM, surface current and bistatic RCS.

e^{-iwt}; eta <f_m, L f_n> I_n = <f_m, E_inc> with E_inc = E0 e_pol exp(ik k_inc.r). Writes pec_plate_*.csv,
pec_plate_Z.npy and pec_plate_*.png to the working directory.
"""
import time

import os

import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import lapack

import peakmom as pm
from peakmom_farfield import ETA0, bistatic_rcs, rwg_vertex_currents

EDGE = np.array([[1, 2], [0, 2], [0, 1]])  # local nodes of the edge opposite vertex 0, 1, 2


def generate_rect_mesh(Lx, Ly, Nx, Ny):
    """Nodes (n, 3) and right triangles (2 Nx Ny, 5) [n1, n2, n3, BC, label] of [0, Lx] x [0, Ly]."""
    X, Y = np.meshgrid(np.linspace(0.0, Lx, Nx + 1), np.linspace(0.0, Ly, Ny + 1))
    nodes = np.column_stack((X.ravel(), Y.ravel(), np.zeros(X.size)))
    n1 = (np.arange(Ny, dtype=np.int64)[:, None]*(Nx + 1) + np.arange(Nx)).ravel()
    n2, n3, n4 = n1 + 1, n1 + Nx + 1, n1 + Nx + 2
    tri = np.stack((np.column_stack((n1, n2, n4)), np.column_stack((n1, n4, n3))), axis=1).reshape(-1, 3)
    return nodes, np.column_stack((tri, np.ones((len(tri), 2), np.int64)))


def create_rwg(t):
    """RWG functions (numrwg, 10) [Tp, Tm, Ep, Em, n1, n2, Vp, Vm, lbl, idx], one per interior edge.

    E is the local index of the free vertex V, (n1, n2) the common edge in the order of Tp, lbl = BC(Tp) BC(Tm);
    rows sorted by (Tp, Tm).
    """
    tri, bc = np.asarray(t[:, :3], np.int64), np.asarray(t[:, 3], np.int64)
    edges = np.sort(tri[:, EDGE], axis=2).reshape(-1, 2)        # row 3 t + v: edge of triangle t opposite vertex v
    order = np.lexsort((edges[:, 1], edges[:, 0]))
    edges = edges[order]
    starts = np.flatnonzero(np.r_[True, np.any(edges[1:] != edges[:-1], axis=1)])
    lens = np.diff(np.r_[starts, len(edges)])
    if np.any(lens > 2):
        raise ValueError('edges shared by more than two triangles: t2rwg holds one RWG per triangle edge')
    inc = order[np.column_stack((starts[lens == 2], starts[lens == 2] + 1)).T]
    (tp, tm), (ep, em) = inc // 3, inc % 3
    rwg = np.column_stack((tp, tm, ep, em, tri[tp, EDGE[ep, 0]], tri[tp, EDGE[ep, 1]], tri[tp, ep], tri[tm, em],
                           bc[tp]*bc[tm]))[np.lexsort((tm, tp))]
    return np.column_stack((rwg, np.arange(len(rwg))))


def create_reverse_connectivity(rwg, numt):
    """t2rwg (numt, 3): signed 1-based RWG index per [triangle, free vertex], + on Tp, - on Tm, 0 on boundary edges."""
    t2rwg = np.zeros((numt, 3), np.int64)
    idx = np.arange(1, len(rwg) + 1, dtype=np.int64)
    t2rwg[rwg[:, 0], rwg[:, 2]] = idx
    t2rwg[rwg[:, 1], rwg[:, 3]] = -idx
    return t2rwg


def demo():
    wavelength = 1.0
    k0 = 2*np.pi/wavelength + 0j
    eta0 = ETA0
    side_x = side_y = 4.0*wavelength
    segments_x = segments_y = 50
    theta_i, phi_i, alpha = 0.0, 0.0, 0.0       # incidence angles and polarization angle [rad]
    E_i_amp = 1.0                               # [V/m]

    nodes, elements = generate_rect_mesh(side_x, side_y, segments_x, segments_y)
    numt = len(elements)
    with open('pec_plate_mesh.csv', 'w') as f:
        np.savetxt(f, np.column_stack((np.arange(len(nodes)), nodes)), fmt=['%d'] + 3*['%.6f'], delimiter=',',
                   header='Node Index,x,y,z', comments='')
        np.savetxt(f, np.column_stack((np.arange(numt), elements)), fmt='%d', delimiter=',',
                   header='\nTriangle Index,n1,n2,n3,BC,Face Label', comments='')
    plt.figure(figsize=(8, 6))
    plt.triplot(nodes[:, 0], nodes[:, 1], elements[:, :3], color='black', lw=1)
    plt.gca().set(title='Triangular Mesh of PEC Plate', xlabel='X (m)', ylabel='Y (m)')
    plt.axis('equal')
    plt.grid(True)
    plt.savefig('pec_plate_mesh.png')
    plt.close()

    rwg = create_rwg(elements)
    numrwg = len(rwg)
    print(f"Counted {numrwg} RWG elements.")
    t2rwg = create_reverse_connectivity(rwg, numt)
    np.savetxt('pec_plate_rwg.csv', rwg, fmt='%d', delimiter=',', header='Tp,Tm,Ep,Em,n1,n2,Vp,Vm,lbl,idx', comments='')
    np.savetxt('pec_plate_t2rwg.csv', np.column_stack((np.arange(numt), t2rwg)), fmt='%d', delimiter=',',
               header='Triangle Index,RWG1,RWG2,RWG3', comments='')
    print(f"PEAKMOM {'.'.join(map(str, pm.version()))} ({os.path.basename(pm.dll_path)}, {os.cpu_count()} threads)")
    verts = nodes[elements[:, :3]]

    # Z_mn = eta0 <f_m, L f_n> is symmetric: one batched call per block of test triangles against
    # the source triangles from the block on, all threads, the transposes filling the rest.
    print("Assembling the global MoM matrix Z...")
    start = time.time()
    Z = np.zeros((numrwg, numrwg), dtype=np.complex128)

    def scatter(blk, rows, cols):
        # blk (nt, ns, 3, 3) into the DOFs of the row and column triangles through local maps
        ids = [np.unique(np.abs(x)) for x in (rows, cols)]
        ids = [i[i != 0] for i in ids]
        maps = [np.zeros(numrwg + 1, np.int64) for _ in ids]
        for m, i in zip(maps, ids):
            m[i] = np.arange(len(i))
        R, C = rows[:, None, :, None], cols[None, :, None, :]
        keep = (R != 0) & (C != 0)
        idx = (maps[0][np.abs(R)] * len(ids[1]) + maps[1][np.abs(C)])[keep]
        val = (eta0 * np.sign(R) * np.sign(C) * blk)[keep]
        n = len(ids[0]) * len(ids[1])
        Z[np.ix_(ids[0] - 1, ids[1] - 1)] += (np.bincount(idx, val.real, n)
                                             + 1j * np.bincount(idx, val.imag, n)).reshape(len(ids[0]), -1)

    tfill = 0.0
    for t0 in range(0, numt, 64):
        t1 = min(t0 + 64, numt)
        clock = time.time()
        r = pm.tested_blocks(verts[t0:t1], verts[t0:], k0, ops=pm.L, tol=1e-8)
        tfill += time.time() - clock
        if r['status'].any():
            print(f"  {np.count_nonzero(r['status'])} pairs above tol (max est {r['est'].max():.1e})")
        scatter(r['L'], t2rwg[t0:t1], t2rwg[t0:])
        if t1 < numt:
            scatter(r['L'][:, t1 - t0:].transpose(1, 0, 3, 2), t2rwg[t1:], t2rwg[t0:t1])
    npairs = numt*(numt + 1)//2
    print(f"Z matrix time: {time.time() - start:.3f} s, of it {tfill:.3f} s in PEAKMOM "
          f"({1e6*tfill/npairs:.3f} us per pair, {npairs} pairs); the rest scatters the blocks")
    np.save('pec_plate_Z.npy', Z)
    plt.figure(figsize=(8, 6))
    plt.imshow(np.abs(Z), cmap='viridis')
    plt.colorbar()
    plt.gca().set(title='Magnitude of Z matrix', xlabel='Column index', ylabel='Row index')
    plt.savefig('pec_plate_absZ.png')       # numrwg^2 pixels: close it or the solve pays for it
    plt.close()

    # V_m = <f_m, E_inc>
    print("Assembling the global RHS vector V...")
    start = time.time()
    st, ct, sp, cp = np.sin(theta_i), np.cos(theta_i), np.sin(phi_i), np.cos(phi_i)
    k_inc = -np.array([st*cp, st*sp, ct])                      # arriving from (theta_i, phi_i)
    e_pol = np.cos(alpha)*np.array([ct*cp, ct*sp, -st]) + np.sin(alpha)*np.array([-sp, cp, 0.0])
    V = np.zeros(numrwg, dtype=np.complex128)
    for t in range(numt):
        fk = pm.basis_builtin(pm.RWG, verts[t])['fk']
        P = pm.pw_moments(verts[t], k0, k_inc, tol=1e-8)['P'][:, 0]
        for a in np.nonzero(t2rwg[t])[0]:
            V[abs(t2rwg[t, a]) - 1] += np.sign(t2rwg[t, a]) * E_i_amp * (e_pol @ fk[:, :, a] @ P)
    np.savetxt('pec_plate_V.csv', V, delimiter=',', fmt='%0.6e')

    print(f"RHS time: {time.time() - start:.3f} s")
    # Z is well conditioned: a single-precision LU and one refinement step in double give the
    # double solution to 3e-11 in half the time and half the extra memory.
    print("Solving the linear system Z * I = V...")
    start = time.time()
    f, piv, info = lapack.cgetrf(Z.astype(np.complex64).T, overwrite_a=1)
    if info == 0:
        coeffs = lapack.cgetrs(f, piv, V.astype(np.complex64), trans=1)[0].astype(complex)
        coeffs = coeffs + lapack.cgetrs(f, piv, (V - Z @ coeffs).astype(np.complex64), trans=1)[0]
    else:
        coeffs = np.linalg.solve(Z, V)
    print(f"Solve time: {time.time() - start:.3f} s")
    np.savetxt('pec_plate_I.csv', coeffs, delimiter=',', fmt='%0.6e')

    J = rwg_vertex_currents(nodes, elements, t2rwg, coeffs).mean(axis=1)     # at the triangle centroids
    np.savetxt('pec_plate_I_mesh.csv', J, delimiter=',', fmt='%0.6e')
    plt.figure(figsize=(8, 6))
    plt.tripcolor(nodes[:, 0], nodes[:, 1], elements[:, :3], facecolors=np.linalg.norm(J, axis=1), edgecolors='k', lw=1)
    plt.colorbar(label='|J| surface current (A/m)')
    plt.gca().set(title='Magnitude of Interpolated Solution on PEC Plate Mesh', xlabel='X (m)', ylabel='Y (m)')
    plt.axis('equal')
    plt.savefig('pec_plate_I_mesh.png')
    plt.close()

    theta_obs = np.linspace(0, np.pi, 181)
    rcs = bistatic_rcs(nodes, elements, t2rwg, coeffs, k0, theta_obs, 0.0, eta=eta0, E0=E_i_amp)['sigma_total']
    np.savetxt('pec_plate_RCS.csv', np.column_stack((theta_obs, rcs)), delimiter=',', fmt='%0.6e')
    plt.figure(figsize=(8, 6))
    plt.plot(np.rad2deg(theta_obs), 10 * np.log10(rcs), label='RCS (dBsm)')
    plt.gca().set(title='Bistatic RCS of PEC Plate', xlabel='Observation Angle θ (deg)', ylabel='RCS (dBsm)')
    plt.legend()
    plt.savefig('pec_plate_RCS.png')


if __name__ == "__main__":
    start = time.time()
    demo()
    print(f"Elapsed time: {time.time() - start:.3f} s")
