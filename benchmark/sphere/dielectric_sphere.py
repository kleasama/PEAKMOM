"""Penetrable sphere (a = 1 m) by RWG Galerkin PMCHWT through PEAKMOM, compared with the Mie series.

e^{-iwt}, E^inc = x e^{ikz}, exterior vacuum (k1, eta1), interior eps_r (1 + i tande), mu_r (1 + i tandm) with
k2 = k1 sqrt(eps mu) (Im k2 >= 0), eta2 = eta1 sqrt(mu/eps).  Equivalent currents J = n x H, M = E x n on the
surface with the outward normal n radiate in medium 1 outside and, as -J, -M, in medium 2 inside; tangential
continuity gives
    [eta1 L1 + eta2 L2      K1 + K2  ] [J]   [<f, E^inc>]
    [   -(K1 + K2)      L1/eta1 + L2/eta2] [M] = [<f, H^inc>]
with the principal-value K blocks: the jump +1/2 n x c of the exterior trace and -1/2 n x c of the interior trace
cancel, so the identity blocks of PEAKMOM are not added (they would enter with opposite signs, the normal of the
interior medium being the reverse of the mesh normal).  Solved balanced, the second row times eta1 and M = eta1 M',
everything over eta1: [[L1 + (eta2/eta1) L2, K1 + K2], [-(K1 + K2), L1 + (eta1/eta2) L2]] [J; M'] =
[<f, E^inc>/eta1; <f, H^inc>].  With sym (sPMCHWT) M' = i M'' and the second row times -i make the system complex
symmetric, [[L1 + (eta2/eta1) L2, i(K1 + K2)], [i(K1 + K2), L1 + (eta1/eta2) L2]] [J; M''] = [<f, E^inc>/eta1;
-i <f, H^inc>], filled from the pairs s >= t alone and solved by LDL^T.  Far field F = (ik1/4 pi) [eta1 u.N_J +/-
v.L_M] with N, L the radiation vectors of J and M (+ v = phi_hat in the E-plane, - v = theta_hat in the H-plane).
"""
import argparse
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, os.pardir, 'kernel'))
import peakmom as pm  # noqa: E402
import mie  # noqa: E402
from sphere import ETA, RHAT, TH, UHAT, Mesh, dof_matrix, icosphere, moments, slots, solve  # noqa: E402


def fill(mesh, k, order, targets, sym=False):
    """Adds <f, L f> and the principal value <f, K f> at the wavenumber k over the RWG DOFs into the (block, weight)
    targets of 'L' and 'K'; sym evaluates the pairs s >= t only and the rest by transposition."""
    r = slots(mesh, k, pm.L | pm.K, order, sym)
    for op, tg in targets.items():
        Z = dof_matrix(mesh, r[op])
        for T, wt in tg:
            T += wt*Z


def media(ka, eps_r, mu_r, tande, tandm):
    """(k1, eta1, k2, eta2, eps, mu) of the exterior vacuum and the interior medium."""
    eps, mu = eps_r*(1 + 1j*tande), mu_r*(1 + 1j*tandm)
    m = np.sqrt(eps*mu)
    if m.imag < 0:
        m = -m
    return ka + 0j, ETA, ka*m, ETA*np.sqrt(mu/eps), eps, mu


def run(level, ka, eps_r, mu_r, tande=0.0, tandm=0.0, order=0, sym=False):
    mesh = Mesh(*icosphere(level))
    N = len(mesh.plus)
    k1, eta1, k2, eta2, eps, mu = media(ka, eps_r, mu_r, tande, tandm)
    rot = 1j if sym else 1.0
    vhat = np.vstack([np.tile([0, 1.0, 0], (TH.size, 1)), np.stack([0*TH, np.cos(TH), -np.sin(TH)], 1)])
    sgn = np.concatenate([np.ones(TH.size), -np.ones(TH.size)])
    Z = np.zeros((2*N, 2*N), complex)
    A, D, KK, KL = Z[:N, :N], Z[N:, N:], Z[:N, N:], Z[N:, :N]
    wl = eta2/eta1
    t0 = time.perf_counter()
    fill(mesh, k1, order, {'L': [(A, 1.0)], 'K': [(KK, 1.0)]}, sym)
    fill(mesh, k2, order, {'L': [(A, wl), (D, 1.0)], 'K': [(KK, 1.0)]}, sym)
    D *= 1/wl - wl
    D += A
    KL[:] = KK
    KL *= -1/rot
    KK *= rot
    t_fill = time.perf_counter() - t0
    asym = max(np.abs(B - B.T).max()/np.abs(B).max() for B in (A, KK))
    H = moments(mesh, ka, np.vstack([[0, 0, 1.0], -RHAT]))
    V = np.concatenate([mesh.todof(H[:, 0, 0]), mesh.todof(H[:, 0, 1])/rot])/eta1
    t0 = time.perf_counter()
    coeffs, cond = solve(Z, V, sym)
    t_solve = time.perf_counter() - t0
    Nd = mesh.todof(H[:, 1:])
    NJ, LM = (np.einsum('n,ndc->dc', x, Nd) for x in (coeffs[:N], rot*eta1*coeffs[N:]))
    F = 1j*ka/(4*np.pi)*(eta1*np.einsum('dc,dc->d', UHAT, NJ) + sgn*np.einsum('dc,dc->d', vhat, LM))
    Fref = np.concatenate(mie.far_field(ka, TH, eps_r=eps, mu_r=mu))
    with np.errstate(divide='ignore', invalid='ignore'):
        db = 10*np.log10(np.abs(F)**2/np.abs(Fref)**2)
    return dict(level=level, N=N, ka=ka, eps=eps, mu=mu, k2=k2, order=order, sym=sym, fill=t_fill, solve=t_solve,
                asym=asym, rms_db=np.sqrt(np.mean(db**2)),
                l2=np.linalg.norm(F - Fref)/np.linalg.norm(Fref), cond=cond, theta=TH, far_mie=Fref, far=F)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--levels', default='1')
    ap.add_argument('--ka', default='1,2')
    ap.add_argument('--eps-r', type=float, default=4.0, help='relative permittivity')
    ap.add_argument('--mu-r', type=float, default=1.0, help='relative permeability')
    ap.add_argument('--tande', type=float, default=0.0, help='electric loss tangent')
    ap.add_argument('--tandm', type=float, default=0.0, help='magnetic loss tangent')
    ap.add_argument('--order', type=int, default=0, help='0: default orders; > 0: that order on every route')
    ap.add_argument('--sym', type=int, choices=(0, 1), default=0,
                    help='1: symmetric PMCHWT, the pairs s >= t only and an LDL^T solve')
    a = ap.parse_args()
    mode = 'sPMCHWT' if a.sym else 'PMCHWT'
    print(f"PEAKMOM {'.'.join(map(str, pm.version()))} ({os.path.basename(pm.dll_path)}), {mode}, "
          f"order {a.order}, eps_r {a.eps_r:g} (tande {a.tande:g}), "
          f"mu_r {a.mu_r:g} (tandm {a.tandm:g})\n")
    print('| level | N | ka | k2 a | RMS dB | L2 far field | cond1 | \\|Z-Z^T\\|/\\|Z\\| | '
          'fill s | solve s |')
    print('|---|---|---|---|---|---|---|---|---|---|')
    for level in map(int, a.levels.split(',')):
        for ka in map(float, a.ka.split(',')):
            r = run(level, ka, a.eps_r, a.mu_r, a.tande, a.tandm, a.order, bool(a.sym))
            print(f"| {level} | {r['N']} | {ka:g} | {np.real_if_close(r['k2']):.3g} | {r['rms_db']:.3f} | "
                  f"{r['l2']:.2e} | {r['cond']:.1e} | {r['asym']:.1e} | {r['fill']:.1f} | "
                  f"{r['solve']:.1f} |",
                  flush=True)
