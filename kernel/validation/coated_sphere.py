"""Coated sphere, current element in the film: two-interface PMCHWT on PEAKMOM blocks against the series.

e^{-iwt} (the spec's e^{+jwt} values conjugated).  Core (r < a - d/2), film (to a + d/2), vacuum outside.
Element Il z at r0 = a x, mid-film.  Surfaces S_a (core-film), S_b (film-vacuum), normals outward; J = n x H,
M = E x n.  Region fields: E_1 = E(b), E_f = E_dip - E_f(b) + E_f(a), E_c = -E_c(a) (E_i(s): field in medium i
of the currents of s).  With T = eta L J + K M (E row), -K J + L M/eta (H row), the PEAKMOM blocks:
    S_b rows: T_1(b) + T_f(b) - T_f(a) = -<f, E_dip>, -<f, H_dip>
    S_a rows: T_f(a) + T_c(a) - T_f(b) = +<f, E_dip>, +<f, H_dip>
Identity terms cancel on each interface (both sides add).  Unknowns [J_b, M_b/eta1, J_a, M_a/eta1].
Mesh: icosphere, flat (planar entry, RT tables of kernel/benchmark/icosphere.py) or curved (6-node, curved
entry, curved/ prototype space).  Element excitation and far field by direct quadrature, adaptive near r0.
python3 coated_sphere.py --geo flat,curved --levels 1,2 --p 1 --d 0.02
"""
import argparse
import json
import multiprocessing as mproc
import os
import sys
import time

import numpy as np
from scipy.linalg import lu_factor, lu_solve

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, os.pardir), os.path.join(HERE, os.pardir, 'benchmark'),
                os.path.join(HERE, os.pardir, os.pardir, 'curved')]
import peakmom as pm                                  # noqa: E402
from coated_series import Coated, directions, medium  # noqa: E402

# spec (e^{+jwt}): core eps 4 - 0.8j, mu 2 - 0.4j; film eps 20 - 40j, mu 1; k1 a = 1; d = 0.02 a
SPEC = dict(k0=1.0, a=1.0, d=0.02, core=(4 + 0.8j, 2 + 0.4j), film=(20 + 40j, 1.0), vac=(1.0, 1.0))


def tri_rule(n):
    g, w = np.polynomial.legendre.leggauss(n)
    g, w = (g + 1)/2, w/2
    u, v = np.meshgrid(g, g, indexing='ij')
    wu, wv = np.meshgrid(w, w, indexing='ij')
    return np.stack([u.ravel(), (v*(1 - u)).ravel()], 1), (wu*wv*(1 - u)).ravel()


class Surface:
    """Icosphere of radius R, level, RT degree p, flat or curved: pair calls, f dS, unknown map P."""

    def __init__(self, geo, level, p, R):
        self.geo, self.p, self.R = geo, p, R
        if geo == 'flat':
            from icosphere import Problem, physical
            pr = Problem(level, p, a=R)
            self.pr, self._physical = pr, physical
            self.nt, self.nbf, self.N = len(pr.V), pr.rt.nbf, pr.N
            P = np.zeros((self.nt*self.nbf, self.N))
            d = pr.dof.ravel()
            P[np.arange(d.size)[d != 0], np.abs(d[d != 0]) - 1] = np.sign(d[d != 0])
            self.tab = None if p == 1 else [(pr.fk[t], pr.df[t], pr.dnxf[t]) for t in range(self.nt)]
        else:
            from basis import Space
            from geometry import Mesh, icosphere
            from curved_sphere import nodes6, tables
            Pt, T = icosphere(level)
            mesh = Mesh(R*Pt, T, lambda m: R*m/np.linalg.norm(m, axis=1)[:, None])
            self.space = sp = Space(mesh, p)
            self.x = nodes6(mesh)
            self.ctab = tables(p)
            self.nt, self.nbf, self.N, P = mesh.nt, sp.nbf, sp.N, sp.P
        self.P = P

    def pair(self, other, t, s, k, order=0):
        if self.geo == 'flat':
            if self.p == 1:
                return pm.tested_pair(self.pr.V[t], other.pr.V[s], k, ops=pm.L | pm.K, order=order)
            return pm.tested_pair(self.pr.V[t], other.pr.V[s], k, ops=pm.L | pm.K, fam=(pm.TABLES, pm.TABLES),
                                  p=self.p, nbf=(self.nbf, self.nbf), tables=(self.tab[t], other.tab[s]), order=order)
        return pm.tested_pair_curved(self.x[t], other.x[s], k, pm.L | pm.K, (pm.TABLES, pm.TABLES), self.p,
                                     (self.nbf, self.nbf), (self.ctab, self.ctab), order)

    def fds(self, t, u):
        """Points y (n, 3) and f dS/du (nbf, n, 3) at reference points u (n, 2) of triangle t."""
        if self.geo == 'flat':
            V = self.pr.V[t]
            val, jac = self.pr.rt.eval(u)
            f, _, _, _, D = self._physical(V[None], val, jac, self.nbf, self.p)
            y = V[0] + u @ np.stack([V[1] - V[0], V[2] - V[0]])
            return y, f[0]*D[0]
        from geometry import monomials
        m = self.space.mesh
        y = m.y(np.array([t]), u)[0]
        W = np.einsum('nm,mac->anc', monomials(u, self.p + 1), self.space.K[t, ..., :3])
        return y, W

    def centroid(self, t):
        return self.fds(t, np.array([[1/3, 1/3]]))[0][0]


# ---- fill (caller threads: worker processes over test rows)

_JOB = {}


def _rows(args):
    t0, t1 = args
    T, S, k, sym, o = _JOB['T'], _JOB['S'], _JOB['k'], _JOB['sym'], _JOB['order']
    nb = T.nbf
    L = np.zeros((t1 - t0, nb, S.nt, nb), complex)
    K = np.zeros_like(L)
    for t in range(t0, t1):
        for s in range(t if sym else 0, S.nt):
            b = T.pair(S, t, s, k, o)
            L[t - t0, :, s], K[t - t0, :, s] = b['L'], b['K']
    return t0, L, K


def blocks(T, S, k, sym, procs, order=0):
    """Slot blocks L, K (nt_T nbf, nt_S nbf) of test surface T, source S at k; sym: s >= t, then mirrored."""
    _JOB.update(T=T, S=S, k=k, sym=sym, order=order)
    nb = T.nbf
    L = np.zeros((T.nt, nb, S.nt, nb), complex)
    K = np.zeros_like(L)
    step = max(1, T.nt//(procs*16))
    chunks = [(i, min(i + step, T.nt)) for i in range(0, T.nt, step)]
    with mproc.get_context('fork').Pool(procs) as pool:
        for t0, l, kk in pool.imap_unordered(_rows, chunks):
            L[t0:t0 + len(l)], K[t0:t0 + len(l)] = l, kk
    L, K = L.reshape(T.nt*nb, -1), K.reshape(T.nt*nb, -1)
    if sym:
        for Z in (L, K):
            for t in range(T.nt):
                Z[(t + 1)*nb:, t*nb:(t + 1)*nb] = Z[t*nb:(t + 1)*nb, (t + 1)*nb:].T
    return T.P.T @ L @ S.P, T.P.T @ K @ S.P


# ---- excitation and far field by quadrature

def _subtri(u3, n):
    """Rule points and weights on the reference sub-triangle with corners u3 (3, 2)."""
    x, w = tri_rule(n)
    J = abs(np.linalg.det(np.stack([u3[1] - u3[0], u3[2] - u3[0]])))
    return u3[0] + x @ np.stack([u3[1] - u3[0], u3[2] - u3[0]]), w*J


def _leaves(S, t, r0, ratio, n, depth=0, u3=None):
    u3 = np.array([[0, 0], [1, 0], [0, 1.0]]) if u3 is None else u3
    y = S.fds(t, np.vstack([u3, u3.mean(0)]))[0]
    size = max(np.linalg.norm(y[i] - y[j]) for i in range(3) for j in range(i))
    if depth < 24 and size > ratio*np.linalg.norm(y[3] - r0):
        m = (u3[[0, 1, 2]] + u3[[1, 2, 0]])/2
        subs = [np.array([u3[0], m[0], m[2]]), np.array([m[0], u3[1], m[1]]), np.array([m[2], m[1], u3[2]]),
                np.array([m[0], m[1], m[2]])]
        return [leaf for q in subs for leaf in _leaves(S, t, r0, ratio, n, depth + 1, q)]
    return [_subtri(u3, n)]


def excitation(S, ser, ratio=0.5, n=8):
    """<f, E_dip>, <f, H_dip> over the unknowns of S."""
    out = np.zeros((2, S.nt, S.nbf), complex)
    for t in range(S.nt):
        for u, w in _leaves(S, t, ser.r0, ratio, n):
            y, W = S.fds(t, u)
            E, H = ser.incident(y)
            out[0, t] += np.einsum('n,anc,nc->a', w, W, E)
            out[1, t] += np.einsum('n,anc,nc->a', w, W, H)
    return out.reshape(2, -1) @ S.P


def radiation(S, k, rhat, n=8):
    """int f e^{-ik rhat.y} dS: (P, N, 3)."""
    u, w = tri_rule(n)
    R = np.zeros((len(rhat), S.nt, S.nbf, 3), complex)
    for t in range(S.nt):
        y, W = S.fds(t, u)
        R[:, t] = np.einsum('n,pn,anc->pac', w, np.exp(-1j*k*rhat @ y.T), W)
    return np.einsum('psc,sd->pdc', R.reshape(len(rhat), -1, 3), S.P)


# ---- run

def cut_dirs(n=361):
    """Directions on the xz plane (phi = 0, 180) and the equator plane, angle 0..360 deg."""
    t = np.radians(np.linspace(0, 360, n) + 1e-6)          # off the poles of the series
    return np.vstack([np.stack([np.sin(t), 0*t, np.cos(t)], 1), np.stack([np.cos(t), np.sin(t), 0*t], 1)])


def run(geo, level, p, d=SPEC['d'], procs=4, spec=SPEC, order=0, save=None, phi0=0.0):
    k0, a = spec['k0'], spec['a']
    ka, eta1 = medium(k0, *spec['vac'])
    kf, etaf = medium(k0, *spec['film'])
    kc, etac = medium(k0, *spec['core'])
    r0 = a*np.array([np.cos(phi0), np.sin(phi0), 0])
    ser = Coated(k0, a - d/2, a + d/2, spec['vac'], spec['film'], spec['core'], r0, [0, 0, 1.0])
    Sa, Sb = Surface(geo, level, p, a - d/2), Surface(geo, level, p, a + d/2)
    Na, Nb = Sa.N, Sb.N
    t0 = time.perf_counter()
    Lbb1, Kbb1 = blocks(Sb, Sb, ka, True, procs, order)
    Lbbf, Kbbf = blocks(Sb, Sb, kf, True, procs, order)
    Laaf, Kaaf = blocks(Sa, Sa, kf, True, procs, order)
    Laac, Kaac = blocks(Sa, Sa, kc, True, procs, order)
    Lbaf, Kbaf = blocks(Sb, Sa, kf, False, procs, order)
    t_fill = time.perf_counter() - t0
    Labf, Kabf = Lbaf.T, Kbaf.T

    def T(L, K, eta):
        return np.block([[eta/eta1*L, K], [-K, eta1/eta*L]])
    Z = np.block([[T(Lbb1, Kbb1, eta1) + T(Lbbf, Kbbf, etaf), -T(Lbaf, Kbaf, etaf)],
                  [-T(Labf, Kabf, etaf), T(Laaf, Kaaf, etaf) + T(Laac, Kaac, etac)]])
    t0 = time.perf_counter()
    eb, ea = excitation(Sb, ser), excitation(Sa, ser)
    t_rhs = time.perf_counter() - t0
    V = np.concatenate([-eb[0]/eta1, -eb[1], ea[0]/eta1, ea[1]])
    t0 = time.perf_counter()
    x = lu_solve(lu_factor(Z, overwrite_a=True, check_finite=False), V)
    t_solve = time.perf_counter() - t0
    J, M = x[:Nb], eta1*x[Nb:2*Nb]
    rh, w = directions(24, 48)
    nd = len(rh)
    rh = np.vstack([rh, cut_dirs()])
    Rb = radiation(Sb, ka, rh)
    NJ, LM = np.einsum('pdc,d->pc', Rb, J), np.einsum('pdc,d->pc', Rb, M)
    F = 1j*ka/(4*np.pi)*(eta1*(NJ - rh*np.einsum('pc,pc->p', rh, NJ)[:, None]) - np.cross(rh, LM))
    Fr = ser.far(rh)
    if save:
        np.savez(os.path.join(save, f'{geo}_L{level}_p{p}_d{d:g}_o{order}.npz'), F=F[nd:], Fr=Fr[nd:], rh=rh[nd:])
    F, Fr, rh = F[:nd], Fr[:nd], rh[:nd]
    err = np.sqrt(w @ np.sum(abs(F - Fr)**2, 1)/(w @ np.sum(abs(Fr)**2, 1)))
    P, Pr = (w @ np.sum(abs(G)**2, 1)/(2*eta1.real) for G in (F, Fr))
    return dict(geo=geo, level=level, p=p, d=d, order=order, phi0=phi0, nt=Sa.nt, N=2*(Na + Nb), err=float(err), power=float(P),
                power_ref=float(Pr), power_err=float(P/Pr - 1), fill_s=round(t_fill, 1),
                rhs_s=round(t_rhs, 1), solve_s=round(t_solve, 1))


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--geo', default='flat,curved')
    ap.add_argument('--levels', default='1,2')
    ap.add_argument('--p', default='1')
    ap.add_argument('--d', default=str(SPEC['d']), help='film thickness(es) / a')
    ap.add_argument('--order', default='0', help='0 frozen, -1 fast, > 0 forced; list')
    ap.add_argument('--pmax-level', type=int, default=2, help='largest level for p > 1')
    ap.add_argument('--phi0', type=float, default=0.0, help='element azimuth on the equator (rad); spec 0')
    ap.add_argument('--max-err', type=float, help='exit 1 when an error exceeds this')
    ap.add_argument('--save', help='folder for far-field cuts (npz)')
    ap.add_argument('--procs', type=int, default=os.cpu_count())
    a = ap.parse_args()
    bad = False
    for d in map(float, a.d.split(',')):
        for g in a.geo.split(','):
            for p in map(int, a.p.split(',')):
                for lv in map(int, a.levels.split(',')):
                    if p > 1 and lv > a.pmax_level:
                        continue
                    for o in map(int, a.order.split(',')):
                        r = run(g, lv, p, d, a.procs, order=o, save=a.save, phi0=a.phi0)
                        print(json.dumps(r), flush=True)
                        bad = bad or (a.max_err is not None and r['err'] > a.max_err)



def _truth(X, p, k):
    """Curved prototype blocks L, K (library scale) of pair X (2, 6, 3) at its truth orders."""
    import importlib.util
    from basis import Space
    from geometry import Mesh
    from solver import pair_blocks
    spec = importlib.util.spec_from_file_location('cacc', os.path.join(HERE, os.pardir, os.pardir, 'curved',
                                                                       'accuracy.py'))
    acc = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(acc)
    m = Mesh(X[:, :3].reshape(6, 3), np.array([[0, 1, 2], [3, 4, 5]]), mid=X[:, 3:])
    B = pair_blocks(Space(m, p), k, np.array([[0, 1]]), 'near', ('L', 'K'), acc.TRUTH[0])
    return {'L': B['L'][0]/(1j/k), 'K': B['K'][0]}


def _rel(b, r):
    return max(float(np.abs(b[o] - r[o]).max()/np.abs(r[o]).max()) for o in ('L', 'K'))


def near_check(level, p, d, npairs=4, nearest=3):
    """Film-crossing pairs (S_b triangle t, the S_a triangles nearest t) at k_f: block errors of L and K.
    curved: curved entry against the prototype at truth orders; flat: same on flat 6-node triangles, and
    (p = 1) the planar entry against the curved entry with RWG on the same flat pair."""
    from curved_sphere import tables
    kf = medium(SPEC['k0'], *SPEC['film'])[0]
    a, tab, nbf = SPEC['a'], tables(p), p*(p + 2)
    rows = []
    for geo in ('flat', 'curved'):
        Sa, Sb = Surface('curved', level, p, a - d/2), Surface('curved', level, p, a + d/2)
        if geo == 'flat':
            for S in (Sa, Sb):
                V = S.x[:, :3]
                S.x = np.concatenate([V, (V[:, [1, 2, 0]] + V[:, [2, 0, 1]])/2], 1)
        ca = np.array([S.x[:, :3].mean(0) for S in [Sa]][0])
        ca = Sa.x[:, :3].mean(1)
        for t in range(0, Sb.nt, max(1, Sb.nt//npairs))[:npairs]:
            cb = Sb.x[t, :3].mean(0)
            for s in np.argsort(np.linalg.norm(ca - cb, axis=1))[:nearest]:
                X = np.stack([Sb.x[t], Sa.x[s]])
                b = pm.tested_pair_curved(X[0], X[1], kf, pm.L | pm.K, (pm.TABLES, pm.TABLES), p, (nbf, nbf),
                                          (tab, tab))
                row = dict(geo=geo, t=t, s=int(s), gap=float(np.linalg.norm(ca[s] - cb)),
                           err=_rel(b, _truth(X, p, kf)))
                if geo == 'flat' and p == 1:
                    row['planar_vs_curved_entry'] = _rel(pm.tested_pair(X[0, :3], X[1, :3], kf, ops=pm.L | pm.K),
                                                         pm.tested_pair_curved(X[0], X[1], kf, pm.L | pm.K))
                rows.append(row)
    return rows
    raise SystemExit(int(bad))
