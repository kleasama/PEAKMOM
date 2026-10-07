"""Penetrable sphere (a = 1 m, E_inc = x exp(ikz), exp(-iwt)): bistatic RCS of the PMCHWT solution on an icosphere
vs Mie, for the relative permittivity and permeability with their loss tangents.

Level L has 20*4^L flat triangles (2N unknowns: the electric and the magnetic current).  Theta = 0 is forward
scattering.
"""
import argparse
import os
import sys

ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
ap.add_argument('--level', type=int, default=3, help='icosphere level, 20*4^level triangles')
ap.add_argument('--ka', type=float, default=2.0, help='electrical size k*a in the exterior')
ap.add_argument('--eps-r', type=float, default=4.0, help='relative permittivity')
ap.add_argument('--mu-r', type=float, default=1.0, help='relative permeability')
ap.add_argument('--tande', type=float, default=0.0, help='electric loss tangent')
ap.add_argument('--tandm', type=float, default=0.0, help='magnetic loss tangent')
ap.add_argument('--tol', type=float, default=1e-6, help='PEAKMOM relative tolerance')
ap.add_argument('--threads', type=int, default=0, help='threads for the fill and the LU solve (0: all logical CPUs)')
ap.add_argument('--sym', type=int, choices=(0, 1), default=1,
                help='1 (default): symmetric PMCHWT, the pairs s >= t only and an LDL^T solve')
ap.add_argument('--show', action='store_true', help='also open the plot window')
a = ap.parse_args()
if a.threads > 0:
    os.environ['OPENBLAS_NUM_THREADS'] = os.environ['MKL_NUM_THREADS'] = str(a.threads)

import numpy as np  # noqa: E402

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'validation'))
import dielectric_sphere  # noqa: E402
import peakmom as pm  # noqa: E402

print(f"PEAKMOM {'.'.join(map(str, pm.version()))} ({os.path.basename(pm.dll_path)}, {a.threads or os.cpu_count()} "
      f"threads)")
name = 'sPMCHWT' if a.sym else 'PMCHWT'
r = dielectric_sphere.run(a.level, a.ka, a.eps_r, a.mu_r, a.tande, a.tandm, a.tol, a.threads, bool(a.sym))
print(f"level {a.level}: {20*4**a.level} triangles, {2*r['N']} unknowns, ka {a.ka:g}, k2 a {r['k2']:.3g}, "
      f"eps_r {r['eps']:.3g}, mu_r {r['mu']:.3g}, tol {a.tol:g}, fill {r['fill']:.1f} s, solve {r['solve']:.1f} s, "
      f"pairs not meeting tol {r['not_met']}")
print(f"{name} vs Mie: RMS {r['rms_db']:.3f} dB, L2 far field {r['l2']:.2e}, cond1 {r['cond']:.1e}")

import matplotlib.pyplot as plt  # noqa: E402

theta, n = np.degrees(r['theta']), r['theta'].size
db = {key: 10*np.log10(4*np.abs(F)**2) for key, F in (('MoM', r['far']), ('Mie', r['far_mie']))}  # sigma/(pi a^2)
fig, ax = plt.subplots(2, 2, figsize=(12, 7), sharex=True, gridspec_kw=dict(height_ratios=[3, 1]))
for col, (part, title) in enumerate(((slice(0, n), r'E-plane ($\phi$ = 0): $\sigma_{\theta\theta}$'),
                                     (slice(n, 2*n), r'H-plane ($\phi$ = 90°): $\sigma_{\phi\phi}$'))):
    ref = db['Mie'][part]
    ax[0, col].plot(theta, ref, 'k-', lw=2.4, label='Mie')
    ax[0, col].plot(theta, db['MoM'][part], 'C0--', lw=1.6, label=name)
    ax[1, col].plot(theta, db['MoM'][part] - ref, 'C0--', lw=1.4)
    ax[0, col].set_title(title)
    ax[1, col].set_xlabel(r'$\theta$ (deg)')
    for axis in ax[:, col]:
        axis.grid(alpha=0.3)
ax[0, 0].set_ylabel(r'$\sigma/\pi a^2$ (dB)')
ax[1, 0].set_ylabel('MoM − Mie (dB)')
ax[0, 1].legend()
loss = ''.join(f', tan{x} {v:g}' for x, v in (('δe', a.tande), ('δm', a.tandm)) if v)
fig.suptitle(f"Penetrable sphere, ka = {a.ka:g}, εr = {a.eps_r:g}, μr = {a.mu_r:g}{loss}: icosphere level {a.level} "
             f"({20*4**a.level} triangles, {2*r['N']} unknowns), tol {a.tol:g}")
fig.tight_layout()
out = f"dielectric_sphere_rcs_L{a.level}_ka{a.ka:g}_eps{a.eps_r:g}_mu{a.mu_r:g}.png"
fig.savefig(out, dpi=130)
print('saved', out)
if a.show:
    plt.show()
