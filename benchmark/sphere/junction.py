"""Coated sphere cut by the plane z = 0 (mom_core): metal faces at junction edges, exact reference.

Core r < rc: PEC or IBC (Zs).  Shell rc < r < 1: one medium, cut by a fictitious annulus into region 1 (z > 0)
and region 2 (z < 0); region 0 outside.  Outer circle: 3-region dielectric junction (0, 1, 2).  Inner circle:
the two core halves (PEC or GIBC) meet the annulus (1 | 2).  The cut is fictitious, so the far field must equal
the coated-sphere series (series.py).

    python3 sphere/junction.py [--level 2] [--p 1] [--curved] [--core pec|ibc] [--ie PMCHWT|PS|CPS]
                               [--core-ie EFIE|MFIE|CFIE] [--rc 0.6] [--eps 2.5] [--zs 30-30j] [--k0 2]
                               [--report]
"""
import argparse
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, os.pardir, 'mom_core')]
import engine as en                 # noqa: E402
import model as mo                  # noqa: E402
import octants as oc                # noqa: E402
import report as rp                 # noqa: E402
import series as se                 # noqa: E402

PW = mo.PlaneWave([0.3, 0.2, 0.93], [1, 0, -0.3/0.93])


def annulus(level, rc):
    """Annulus rc < r < 1 in z = 0, normal +z.  Each ring has the 4 2^level equator points of the octasphere
    (uniform angle from +x); rings at uniform radii: spacing near the equator edge at level 1, halved per level."""
    n = 4*2**level
    nr = max(1, round((1 - rc)/(np.pi/4)))*2**max(level - 1, 0)
    r, a = np.linspace(rc, 1, nr + 1), 2*np.pi*np.arange(n)/n
    P = np.stack([np.outer(r, np.cos(a)), np.outer(r, np.sin(a)), np.zeros((nr + 1, n))], 2).reshape(-1, 3)
    i, j = np.meshgrid(np.arange(nr), np.arange(n), indexing='ij')
    v = lambda di, dj: ((i + di)*n + (j + dj) % n).ravel()
    T = np.concatenate([np.stack([v(0, 0), v(1, 1), v(0, 1)], 1), np.stack([v(0, 0), v(1, 0), v(1, 1)], 1)])
    return P, T


def ring_map(level, rc):
    """Mid-node map of the annulus: midpoints of the outer and inner ring edges onto their circles."""
    c = np.cos(np.pi/(4*2**level))

    def f(m):
        r = np.linalg.norm(m, axis=1)
        out = m.copy()
        for R in (1.0, rc):
            on = np.abs(r - R*c) < 1e-12
            out[on] *= R/r[on, None]
        return out
    return f


def build(k0=2.0, level=2, p=1, curved=False, core='pec', ie='PMCHWT', core_ie='EFIE', rc=0.6, eps=2.5,
          zs=30 - 30j, cut=True, model=mo.Model):
    """Model of the cut coated sphere (cut False: one shell region, no annulus); model: the class."""
    m = model(k0, [(1, 1)] + [(eps, 1)]*(2 if cut else 1))
    P, T = oc.octasphere(level)
    up = P[T].mean(1)[:, 2] > 0
    mk = (lambda Q, S, f: en.curved(Q, S, p, f)) if curved else (lambda Q, S, f: en.flat(Q, S, p))
    halves = ((T[up], 1), (T[~up], 2)) if cut else ((T, 1),)
    for t, r in halves:
        m.add(mk(P, t, oc.UNIT), mo.Face('PEN', 0, r, ie))
        metal = (mo.Face('PEC', r, -1, core_ie, 0.5) if core == 'pec'
                 else mo.Face('GIBC', r, -1, core_ie, 0.5, law=zs))
        m.add(mk(rc*P, t, lambda q: rc*oc.UNIT(q)), metal)
    if cut:
        m.add(mk(*annulus(level, rc), ring_map(level, rc)), mo.Face('PEN', 1, 2, ie))
    return m


def reference(k0=2.0, core='pec', rc=0.6, eps=2.5, zs=30 - 30j, src=(PW,)):
    """Coated-sphere series."""
    return se.Layered(k0, [1.0, rc], [(1, 1), (eps, 1)], core, list(src), zs=zs)


def run(level=2, p=1, curved=False, core='pec', ie='PMCHWT', core_ie='EFIE', rc=0.6, eps=2.5, zs=30 - 30j,
        k0=2.0, cut=True, model=mo.Model):
    """N, junction unknowns, far field F on mo.directions(), its error against the series (weighted L2), the
    reciprocity error, the model and its currents x (first source).
    One fill, LU in place of Z (peak memory one Z), three right-hand sides."""
    m = build(k0, level, p, curved, core, ie, core_ie, rc, eps, zs, cut, model)
    d, w = mo.directions()
    ka, pa, kb, pb = np.array([.6, 0, .8]), np.array([0, 1., 0]), np.array([-.8, .6, 0]), np.array([0, 0, 1.])
    src = [PW, mo.PlaneWave(ka, pa), mo.PlaneWave(-kb, pb)]
    t = [time.perf_counter()]
    Z = m.fill()
    t.append(time.perf_counter())
    b = np.column_stack([m.rhs([s]) for s in src])
    t.append(time.perf_counter())
    x = en.solve(Z, b)
    t.append(time.perf_counter())
    F = m.far(x[:, 0], d)
    ref = reference(k0, core, rc, eps, zs).far(d)
    A, B = m.far(x[:, 1], kb[None])[0] @ pb, m.far(x[:, 2], -ka[None])[0] @ pa
    return dict(N=m.N, junction=m.N - m.nset, F=F, model=m, x=x[:, 0],
                times=dict(zip(('fill', 'rhs', 'solve'), map(float, np.diff(t)))),
                far=float(np.sqrt(w @ np.sum(abs(F - ref)**2, 1)/(w @ np.sum(abs(ref)**2, 1)))),
                rec=float(abs(A - B)/abs(A)))


def document(R, r, ref):
    """Report of the run r against the series ref."""
    for k, v in (('far error', f"{r['far']:.1e}"), ('reciprocity error', f"{r['rec']:.1e}"), ('unknowns', r['N']),
                 ('junction unknowns', r['junction'])):
        R.key(k, v)
    R.section('Geometry and mesh')
    R.surface(r['model'], r['x'], 'Mesh, -y half cut away, and electric current on the outer surface', cut=(0, -1, 0))
    R.model(r['model'])
    R.section('Results')
    t = np.linspace(-np.pi, np.pi, 361)
    fig = R.canvas(7, 3)
    a, b = fig.subplots(1, 2)
    for j, plane in enumerate(('xz', 'yz')):
        d = np.zeros((len(t), 3))
        d[:, j], d[:, 2] = np.sin(t), np.cos(t)
        F, S = r['model'].far(r['x'], d), ref.far(d)
        rcs = lambda E: 10*np.log10(4*np.pi*np.sum(abs(E)**2, 1))
        a.plot(np.degrees(t), rcs(S), f'C{j}-', lw=1, label=f'series, {plane}')
        a.plot(np.degrees(t), rcs(F), f'C{j}o', ms=3, markevery=8, label=f'MoM, {plane}')
        b.semilogy(np.degrees(t), np.linalg.norm(F - S, axis=1)/np.linalg.norm(S, axis=1).max(), f'C{j}', label=plane)
    a.set(xlabel='angle from +z [deg]', ylabel='bistatic RCS [dBsm]')
    b.set(xlabel='angle from +z [deg]', ylabel='error / maximum of the series')
    for ax in (a, b):
        ax.grid(alpha=0.3)
        ax.legend(fontsize=7)
    R.figure(fig, 'Bistatic RCS and error against the series')
    R.runtime([('run', r['N'], r['times'])])


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--level', type=int, default=2)
    ap.add_argument('--p', type=int, default=1)
    ap.add_argument('--curved', action='store_true')
    ap.add_argument('--core', default='pec', choices=('pec', 'ibc'))
    ap.add_argument('--ie', default='PMCHWT', choices=mo.IES['PEN'])
    ap.add_argument('--core-ie', default='EFIE', choices=mo.IES['PEC'])
    ap.add_argument('--rc', type=float, default=0.6)
    ap.add_argument('--eps', type=complex, default=2.5)
    ap.add_argument('--zs', type=complex, default=30 - 30j)
    ap.add_argument('--k0', type=float, default=2.0)
    ap.add_argument('--uncut', action='store_true')
    ap.add_argument('--max-far', type=float, help='exit 1 if the far error is larger')
    rp.option(ap, 'junction', phase=True)
    a = ap.parse_args(argv)
    R = rp.start(a.report, 'junction', 'Coated sphere cut at z = 0', argv, phase=a.phase)
    out = run(a.level, a.p, a.curved, a.core, a.ie, a.core_ie, a.rc, a.eps, a.zs, a.k0, not a.uncut)
    print('N %(N)d junction %(junction)d far %(far).3g rec %(rec).3g' % out)
    if R:
        document(R, out, reference(a.k0, a.core, a.rc, a.eps, a.zs))
        R.write()
    return int(a.max_far is not None and out['far'] > a.max_far)


if __name__ == '__main__':
    sys.exit(main())
