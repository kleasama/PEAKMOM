"""PEC sphere (a = 1 m, E_inc = x exp(ikz), exp(-iwt)): bistatic RCS of EFIE, MFIE and CFIE on an icosphere vs Mie.

Level L has 20*4^L flat triangles (L = 4: 5120 and about 4 GB for the dense matrices). Theta = 0 is forward scattering.
"""
import argparse
import os
import sys

ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
ap.add_argument('--level', type=int, default=3, help='icosphere level, 20*4^level triangles')
ap.add_argument('--ka', type=float, default=2.0, help='electrical size k*a')
ap.add_argument('--tol', type=float, default=1e-6, help='PEAKMOM relative tolerance')
ap.add_argument('--threads', type=int, default=0, help='threads for the fill and the LU solve (0: all logical CPUs)')
ap.add_argument('--show', action='store_true', help='also open the plot window')
a = ap.parse_args()
if a.threads > 0:
    os.environ['OPENBLAS_NUM_THREADS'] = os.environ['MKL_NUM_THREADS'] = str(a.threads)

import numpy as np  # noqa: E402

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'validation'))
import sphere  # noqa: E402

r = sphere.run(a.level, a.ka, a.tol, a.threads)
print(f"level {a.level}: {20*4**a.level} triangles, {r['N']} RWG, ka {a.ka:g}, tol {a.tol:g}, "
      f"fill {r['fill']:.1f} s, pairs not meeting tol {r['not_met']}")
print('form   RMS dB   L2 far field   L2 current   cond1')
for name, db, l2f, l2j, cond in r['rows']:
    print(f'{name}   {db:6.3f}   {l2f:12.2e}   {l2j:10.2e}   {cond:7.1e}')

import matplotlib.pyplot as plt  # noqa: E402

theta, n = np.degrees(r['theta']), r['theta'].size
db = {name: 10*np.log10(4*np.abs(F)**2) for name, F in dict(r['far'], Mie=r['far_mie']).items()}  # sigma/(pi a^2)
styles = dict(EFIE='C0--', MFIE='C1:', CFIE='C2-.')
fig, ax = plt.subplots(2, 2, figsize=(12, 7), sharex=True, gridspec_kw=dict(height_ratios=[3, 1]))
for col, (part, title) in enumerate(((slice(0, n), r'E-plane ($\phi$ = 0): $\sigma_{\theta\theta}$'),
                                     (slice(n, 2*n), r'H-plane ($\phi$ = 90°): $\sigma_{\phi\phi}$'))):
    ref = db['Mie'][part]
    ax[0, col].plot(theta, ref, 'k-', lw=2.4, label='Mie')
    for name, style in styles.items():
        ax[0, col].plot(theta, db[name][part], style, lw=1.6, label=name)
        ax[1, col].plot(theta, db[name][part] - ref, style, lw=1.4)
    ax[0, col].set_title(title)
    ax[1, col].set_xlabel(r'$\theta$ (deg)')
    for axis in ax[:, col]:
        axis.grid(alpha=0.3)
ax[0, 0].set_ylabel(r'$\sigma/\pi a^2$ (dB)')
ax[1, 0].set_ylabel('MoM − Mie (dB)')
ax[0, 1].legend()
fig.suptitle(f"PEC sphere, ka = {a.ka:g}: icosphere level {a.level} ({20*4**a.level} triangles, {r['N']} RWG), "
             f"tol {a.tol:g}")
fig.tight_layout()
out = f'pec_sphere_rcs_L{a.level}_ka{a.ka:g}.png'
fig.savefig(out, dpi=130)
print('saved', out)
if a.show:
    plt.show()
