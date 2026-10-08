"""EMCC benchmark targets (Woo et al., IEEE AP Magazine 1993): monostatic RCS of the PEC NASA almond at 1.19 GHz
and of the ogive at 1.18 GHz by RWG Galerkin CFIE through PEAKMOM, on parametric meshes with slivers at the tips.

Azimuth phi sweeps the plane z = 0 of the body axis x; phi = 0 looks at the +x end (the almond's point); HH has
E in that plane, VV along z.  Reference curves (dBsm vs phi) are overlaid when validation/data/<target>_<pol>.csv
exist; the tables report the fill, the pairs not meeting tol and the RCS at a few angles per mesh.
"""
import argparse
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir))
import peakmom as pm  # noqa: E402
from sphere import ETA, Mesh, fill, moments, solve  # noqa: E402

C0 = 299792458.0
INCH = 0.0254
TARGETS = {
    'almond': dict(f=1.19e9, length=9.936*INCH, span=(-0.416667, 0.583333)),
    'ogive': dict(f=1.18e9, length=10*INCH, span=(-5.0, 5.0)),
}


def almond_section(t):
    """Semi-axes (y, z) over the length d of the NASA almond at x = d t."""
    d = TARGETS['almond']['length']
    if t < 0:
        w = np.sqrt(max(0.0, 1 - (t/0.416667)**2))
        return 0.193333*d*w, 0.064444*d*w
    w = np.sqrt(max(0.0, 1 - (t/2.08335)**2)) - 0.96
    return 4.83345*d*w, 1.61115*d*w


def ogive_section(x):
    """Radius of the EMCC ogive (half angle 22.62 deg, length 10 in, radius 1 in) at x inches, both semi-axes."""
    a = np.radians(22.62)
    r = INCH*max(0.0, np.sqrt(max(0.0, 1 - (x/5)**2*np.sin(a)**2)) - np.cos(a))/(1 - np.cos(a))
    return r, r


def body_mesh(target, h, hmin, npsi=None, uniform=False):
    """Parametric mesh of the body of revolution-like target: rings of npsi points at axial stations spaced by the
    ring segment length (at least hmin, at most h), or uniformly by h (needles at the tips); fans at the two
    ends; returns P, T oriented outward."""
    sec = almond_section if target == 'almond' else ogive_section
    t0, t1 = TARGETS[target]['span']
    scale = TARGETS[target]['length'] if target == 'almond' else INCH
    rmax = max(sec(t)[0] for t in np.linspace(t0, t1, 2001))
    npsi = npsi or max(8, int(np.ceil(2*np.pi*rmax/h)))
    psi = np.linspace(0, 2*np.pi, npsi, endpoint=False)
    if uniform:
        xs = list(np.linspace(t0, t1, max(3, int(np.ceil((t1 - t0)*scale/h)) + 1)))
    else:
        xs = [t0]
        while True:
            t = xs[-1]
            ry, rz = sec(t)
            seg = np.pi*(ry + rz)/npsi               # ring segment length (ellipse perimeter / npsi, approx.)
            dt = min(h, max(seg, hmin))/scale
            if t + dt >= t1 - 0.25*dt:
                break
            xs.append(t + dt)
        xs.append(t1)
    P = [np.array([scale*t0, 0, 0])]
    rings = []
    for t in xs[1:-1]:
        ry, rz = sec(t)
        rings.append(len(P))
        P.extend(np.array([scale*t, ry*np.cos(q), rz*np.sin(q)]) for q in psi)
    tip = len(P)
    P.append(np.array([scale*t1, 0, 0]))
    T = []
    r0 = rings[0]
    T.extend((0, r0 + (j + 1) % npsi, r0 + j) for j in range(npsi))
    for a, b in zip(rings[:-1], rings[1:]):
        for j in range(npsi):
            j1 = (j + 1) % npsi
            T.append((a + j, a + j1, b + j1))
            T.append((a + j, b + j1, b + j))
    r1 = rings[-1]
    T.extend((tip, r1 + j, r1 + (j + 1) % npsi) for j in range(npsi))
    return np.array(P), np.array(T)


def monostatic(mesh, k, phis, tol, threads=0):
    """Monostatic RCS (m^2) by EFIE, MFIE and CFIE for HH and VV at the azimuths phis (radians) in the plane
    z = 0: out[form][pol], the pairs not meeting tol and the condition estimates per form."""
    ZL, ZM, not_met = fill(mesh, k, tol, threads)
    kh = -np.stack([np.cos(phis), np.sin(phis), np.zeros_like(phis)], 1)
    H = moments(mesh, k, kh)                                             # (slots, angles, 3)
    Nd = mesh.todof(H)                                                   # (dofs, angles, 3)
    pols = {'HH': np.stack([-np.sin(phis), np.cos(phis), np.zeros_like(phis)], 1),
            'VV': np.tile([0.0, 0.0, 1.0], (len(phis), 1))}
    VE, VH = {}, {}
    for pol, p in pols.items():
        VE[pol] = mesh.todof(np.einsum('dc,sdc->sd', p, H))
        nxh = np.cross(np.repeat(mesh.n, 3, axis=0)[:, None, :], np.cross(kh, p)[None, :, :])   # n x (k x p)
        VH[pol] = mesh.todof(np.einsum('sdc,sdc->sd', nxh, H))/ETA
    out, cond = {}, {}
    for form, Z, rhs in (('EFIE', ZL, VE), ('MFIE', ZM, VH),
                         ('CFIE', 0.5*(ZL + ETA*ZM), {q: 0.5*(VE[q] + ETA*VH[q]) for q in pols})):
        I, cond[form] = solve(Z, np.concatenate([rhs['HH'], rhs['VV']], axis=1))
        out[form] = {}
        for i, (pol, p) in enumerate(pols.items()):
            coef = I[:, i*len(phis):(i + 1)*len(phis)]                   # (dofs, angles)
            F = 1j*k*ETA/(4*np.pi)*np.einsum('dc,dc->d', p, np.einsum('nd,ndc->dc', coef, Nd))
            out[form][pol] = 4*np.pi*np.abs(F)**2
    return out, not_met, cond


def reference(target, pol):
    fn = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', f'{target}_{pol}.csv')
    return np.loadtxt(fn, delimiter=',') if os.path.exists(fn) else None


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--targets', default='almond,ogive')
    ap.add_argument('--h', default='0.125,0.0625', help='edge targets in wavelengths, one mesh each')
    ap.add_argument('--hmin', type=float, default=0.02, help='smallest axial step in wavelengths')
    ap.add_argument('--uniform', action='store_true', help='stations uniformly spaced: needles at the tips')
    ap.add_argument('--tol', type=float, default=1e-6)
    ap.add_argument('--threads', type=int, default=0)
    ap.add_argument('--csv', default='', help='directory for the RCS curves')
    a = ap.parse_args()
    phis = np.radians(np.arange(0.0, 180.5, 1.0))
    print(f"PEAKMOM {'.'.join(map(str, pm.version()))} ({os.path.basename(pm.dll_path)}), CFIE, tol {a.tol:g}\n")
    print('| target | mesh (h/lambda, hmin/lambda or uniform) | triangles | N | min angle deg | NOT_MET | fill+solve s | '
          'form | cond1 | pol | RCS dBsm at 0, 30, 60, 90, 120, 150, 180 deg | RMS dB vs CFIE | RMS dB vs ref |')
    print('|---|---|---|---|---|---|---|---|---|---|---|---|---|')
    for target in a.targets.split(','):
        f = TARGETS[target]['f']
        lam = C0/f
        k = 2*np.pi/lam
        for hl in map(float, a.h.split(',')):
            P, T = body_mesh(target, hl*lam, a.hmin*lam, uniform=a.uniform)
            mesh = Mesh(P, T)
            e = [mesh.V[:, (i + 1) % 3] - mesh.V[:, i] for i in range(3)]
            ang = min(np.degrees(np.arccos(np.clip(-np.einsum('ij,ij->i', e[i], e[(i + 2) % 3])
                                                   / np.linalg.norm(e[i], axis=1)/np.linalg.norm(e[(i + 2) % 3], axis=1),
                                                   -1, 1))).min() for i in range(3))
            t0 = time.perf_counter()
            rcs, not_met, cond = monostatic(mesh, k, phis, a.tol, a.threads)
            dt = time.perf_counter() - t0
            for form in ('CFIE', 'EFIE', 'MFIE'):
                for pol in ('HH', 'VV'):
                    db = 10*np.log10(rcs[form][pol])
                    dbc = 10*np.log10(rcs['CFIE'][pol])
                    ref = reference(target, pol)
                    rms = f'{np.sqrt(np.mean((np.interp(np.degrees(phis), ref[:, 0], ref[:, 1]) - db)**2)):.2f}' \
                        if ref is not None else 'n/a'
                    at = ', '.join(f'{db[i]:.1f}' for i in range(0, 181, 30))
                    print(f'| {target} | {hl:g}, {"uniform" if a.uniform else a.hmin} | {len(T)} | {len(mesh.plus)} | {ang:.1f} | {not_met} | '
                          f'{dt:.1f} | {form} | {cond[form]:.1e} | {pol} | {at} | '
                          f'{np.sqrt(np.mean((db - dbc)**2)):.2f} | {rms} |', flush=True)
                    if a.csv:
                        np.savetxt(os.path.join(a.csv, f'{target}_h{hl:g}_{form}_{pol}.csv'),
                                   np.column_stack([np.degrees(phis), db]), delimiter=',',
                                   header='phi_deg,rcs_dbsm')
