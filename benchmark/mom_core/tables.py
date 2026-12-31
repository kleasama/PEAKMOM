"""Values of the handbook tables that no benchmark script prints, by table label (without tab:).  A study, not a part of
the engine.  Far error: relative L2 over the 60 directions RH of testlib if not stated.  Table rim: rim.py.
Usage: python3 mom_core/tables.py [--threads N] [LABEL ...]; default: deembed (1 s); all: about 1 h."""
import argparse
import copy
import itertools
import json
import multiprocessing
import os
import sys
import tempfile
import time
from unittest import mock

import numpy as np

from testlib import HERE, PW, RH, T, UNIT, model_of, one_region, rel, solve, theorems     # first: skip, paths
import engine as en
import model as mo
import octants as oc
import rim
import series as se
import sheets
from geometry import icosphere, octasphere, split

SIDE = dict(k=[0.3, 0.2, 0.93], e=[1, 0, -0.3/0.93])                         # oblique plane wave
AIR, Z2 = (1, 1), np.array([[1, 0.3], [0.3, 1]])


def say(*cells):
    print('  '.join('%.2e' % c if isinstance(c, float) else str(c) for c in cells), flush=True)


def far(k0, media, part, src=PW, Z=None):
    return solve(model_of(k0, media, part), [src], RH, Z)[1]


def gibc(a, b, law, ie='EFIE', alpha=0.5):
    return mo.Face('GIBC', a, b, ie, alpha, law=law)


def ibc_series(zs):
    return se.Layered(1.3, [1.0], [AIR], 'ibc', [PW], zs=zs).far(RH)


def sheet_series(z, src=PW):
    """Sheet impedance z in air, unit sphere, k0 1.3."""
    return se.Layered(1.3, [1.0], [AIR]*2, None, [src], sheets={1: z}).far(RH)


def surface(geo, level, p):
    return en.flat(*icosphere(level), p) if geo == 'flat' else en.curved(*icosphere(level), p, UNIT)


def psmix():
    """Reference: PMCHWT, p = 2, each triangle cut in 16; test meshes p = 1, cut in 4."""
    Ps, Ts = octasphere(1)
    up = Ps[Ts].mean(1)[:, 2] > 0

    def run(ie, disc, cuts, p, inward=False):
        m = mo.Model(2.0, [AIR, (2.5, 1), (4, 1)])
        for t, r in ((Ts[up], 1), (Ts[~up], 2)):
            Q, t = split(Ps, t, cuts, False)
            m.add(en.flat(Q, t[:, ::-1] if inward else t, p), mo.Face('PEN', *((r, 0) if inward else (0, r)), ie))
        for su, sv in itertools.product((1, -1), (1, -1)):
            m.add(en.flat(*split(*oc.quarter(2, 2, su, sv), cuts, False), p), disc)
        Z = m.fill()
        x = en.solve(Z, m.rhs([mo.PlaneWave(*SIDE.values())]))
        return m.far(x, RH)
    for kind in ('PEC', 'PMC', 'PEN'):
        disc = mo.Face(kind, 1, 2)
        F = run('PMCHWT', disc, 2, 2)
        full = [rel(run(ie, disc, 1, 1), F) for ie in ('PMCHWT', 'PS', 'CPS')]
        disc = mo.Face('PEN', 1, 2, 'PS') if kind == 'PEN' else disc
        with one_region():
            one = [rel(run('PS', disc, 1, 1, inward), F) for inward in (False, True)]
            fine = rel(run('PS', disc, 2, 1), F)
        say(kind, 'PMCHWT, PS, CPS:', *full, ' one-region 0|r, r|0:', *one, 'fine mesh, 0|r:', fine)


def psres():
    k0, med = 1.3, [AIR, (4, 1)]
    for lev in (1, 2):
        F = [far(k0, med, (surface('curved', lev, 2), mo.Face('PEN', 0, 1, ie))) for ie in ('PS', 'PMCHWT')]
        say('PS against PMCHWT, level', lev, rel(*F))
    S = surface('curved', 1, 2)
    for ie in ('PS', 'CPS', 'PMCHWT'):
        Z = (model_of(k, med, (S, mo.Face('PEN', 0, 1, ie))).fill() for k in np.linspace(2.5, 3, 11))
        c = [float(np.linalg.cond(q)) for q in Z]
        say('cond, k0 2.50 to 3.00 step 0.05:', ie, *c)
    S, z = surface('curved', 2, 2), mo.Stack([(4, 1, 0, 0.03)]).z(k0, AIR)
    for ie in ('PS', 'CFIE', 'EFIE'):
        m = model_of(k0, [AIR]*2, (S, gibc(0, 1, z, ie)))
        Z = m.fill()
        c = [] if ie == 'EFIE' else ['cond', float(np.linalg.cond(Z))]
        say('film eps 4, t 0.03, level 2:', ie, 'N', m.N, *c, 'far', rel(solve(m, [PW], RH, Z)[1], sheet_series(z)))
    st, med = mo.Stack([(1, 1, 30, 0.01)]), [AIR, (2, 1)]
    m = model_of(k0, med, (surface('curved', 1, 2), gibc(0, 1, st, 'PS')))
    L = se.Layered(k0, [1.0], med, None, [PW], sheets={1: st.z(k0, med[1])})
    E, H = m.fields(solve(m, [PW])[0], 0.5*RH[:6], 1)
    say('shielding film sigma 30, fields of region b', *map(rel, (E, H), L.fields(0.5*RH[:6])))


def rimrow(levels=(1, 2, 3)):
    ka, pa, kb, pb = np.array([.6, 0, .8]), np.array([0, 1., 0]), np.array([-.8, .6, 0]), np.array([0, 0, 1.])

    def run(lev, law, csheet=1.0, gamma=1, wall=False):
        """(far field, reciprocity error); law None: PEC."""
        Q, t = octasphere(lev)
        low = (Q[t].mean(1)[:, 2] < 0).astype(int)
        Q = Q*np.array([1, 1, 0]) + np.sign(Q)*np.abs(Q)**gamma*np.array([0, 0, 1])
        Q[:, :2] *= np.sqrt((1 - Q[:, 2]**2)/np.maximum((Q[:, :2]**2).sum(1), 1e-300))[:, None]
        metal, S = mo.Face('PEC', 0, 1) if law is None else gibc(0, 1, law), en.curved(Q, t, 2, UNIT)
        with mock.patch.object(sheets, 'CSHEET', csheet):
            m = model_of(2.0, [AIR, (2.5, 1)], (S, metal) if wall else (S, [mo.Face('PEN', 0, 1), metal], low))
            Z = m.fill()
        f = lambda k, e, d: solve(m, [mo.PlaneWave(k, e)], d, Z)[1]
        A, B = f(ka, pa, kb[None])[0] @ pb, f(-kb, pb, -ka[None])[0] @ pa
        return f(SIDE['k'], SIDE['e'], RH), float(abs(A - B)/abs(A))
    say('Zs 1e-6i against PEC', rel(run(1, 1e-6j)[0], run(1, None)[0]))
    say('law diag(Zs, Zs)', rel(run(1, 10j)[0], run(1, np.diag([10j, 10j]), np.inf)[0]))
    F = {}
    for lev in levels:
        F[lev] = [run(lev, None)[0]]
        for z in (10j, 50 + 50j):
            F[lev] += [run(lev, z)[0], run(lev, np.diag([z, z]), 0.0)[0]]
            shield, mean = F[lev][-2:]
            say('level', lev, 'Zs', z, 'against mean + sheet', rel(shield, mean), 'against PEC', rel(shield, F[lev][0]))
    for lev in levels[:-1]:
        e = [rel(F[lev][i], F[levels[-1]][i]) for i in (1, 2, 0)]
        say('level', lev, 'against', levels[-1], '10i, mean + sheet, PEC:', *e)
        say('wall, no rim, 10i, level', lev, 'reciprocity', run(lev, 10j, wall=True)[1])
    for z in (50 + 50j, 10j):
        say('level 2 Zs', z, 'reciprocity, gamma 1, 1.5, 2:', *(run(2, z, gamma=g)[1] for g in (1, 1.5, 2)))


def ibcrow():
    zs, st = 150 - 150j, mo.Stack([(1, 1, 100, 0.01)])
    for geo, p, lev in [*itertools.product(('flat', 'curved'), (1, 2), (1, 2)), ('curved', 3, 1)]:
        S = surface(geo, lev, p)
        e = [rel(far(1.3, [AIR], (S, gibc(0, -1, zs, ie, 0.3))), ibc_series(zs)) for ie in ('EFIE', 'CFIE', 'MFIE')]
        say(geo, 'p', p, 'level', lev, 'EFIE, CFIE, MFIE:', *e)
    for lev in (1, 2):
        F = far(1.3, [AIR]*2, (surface('curved', lev, 2), gibc(0, 1, st, 'CFIE', 0.3)))
        say('GIBC CFIE, curved p 2, level', lev, rel(F, sheet_series(st.z(1.3, AIR))))
    for geo, p in (('flat', 1), ('curved', 2)):
        S, sec = surface(geo, 3, p), []
        for face in (gibc(0, -1, zs, 'CFIE', 0.3), mo.Face('PEC', 0, -1, 'CFIE', 0.3)):
            m, t0 = model_of(1.3, [AIR], (S, face)), time.time()
            m.fill()
            sec.append(time.time() - t0)
        say(geo, 'p', p, 'level 3, fill [s] of IBC CFIE, PEC CFIE: %.1f %.1f' % tuple(sec))


def optical(parts):
    """(far field, optical-theorem error e) of the parts on an eps 2.5 sphere, k0 1."""
    d, w = mo.directions()
    F = solve(model_of(1.0, [AIR, (2.5, 1)], *parts), [PW], np.vstack([d, [[0, 0, 1]]]))[1]
    s = w @ np.sum(abs(F[:-1])**2, 1)
    return F, float((4*np.pi*F[-1, 0].imag - s)/s)


def thin_shell(level, eps, a, b):
    """Near E of the closed hemisphere shell b < r < a, eps, in free space, flat p 2, k0 1 (PMCHWT)."""
    Q, t = octasphere(level)
    n, up, eq = len(Q), t[Q[t].mean(1)[:, 2] > 0], np.flatnonzero(abs(Q[:, 2]) < 1e-12)
    eq = eq[np.argsort(np.arctan2(Q[eq, 1], Q[eq, 0]))]
    ring = np.array([q for u, v in zip(eq, np.roll(eq, -1)) for q in ((u, n + v, v), (u, n + u, n + v))])
    P = np.vstack([a*Q, b*Q])
    ring = rim._orient(P, ring, lambda X: np.tile([0, 0, -1.0], (len(X), 1)))
    used, tri = np.unique(np.vstack([up, up[:, ::-1] + n, ring]), return_inverse=True)
    return rim._out(model_of(1.0, [AIR, (eps, 1)], (en.flat(P[used], tri.reshape(-1, 3), 2), mo.Face('PEN', 0, 1))))[0]


def ifimp():
    PEN, PEC = mo.Face('PEN', 0, 1), mo.Face('PEC', 0, 1)
    for lev in (1, 2):
        Q, t = icosphere(lev)
        e = lambda f: optical([(en.flat(Q, t, 1), [PEN, f], (Q[t].mean(1)[:, 2] > 0.5).astype(int))])[1]
        G, e0 = lambda z: gibc(0, 1, z), e(PEC)
        say('level', lev, 'PEC cap e', e0, ' e - e_PEC: IBC 1i', e(G(1j)) - e0, 'IBC 0.025i', e(G(0.025j)) - e0,
            'GIBC 1i', e(G(1j*Z2)) - e0, ' e: GIBC 2000i', e(G(2000j*Z2)))
    F = far(1.3, [AIR, (3, 1)], (surface('curved', 1, 2), [gibc(0, 1, 150 - 150j)], np.zeros(len(T), int)))
    say('closed IBC interface', rel(F, ibc_series(150 - 150j)))
    eps, t = 1 + 2000j, 0.01
    for lev in (2, 3):
        E, (Q, tri) = thin_shell(lev, eps, 1, 1 - t), octasphere(lev)
        up, st = Q[tri].mean(1)[:, 2] > 0, mo.Stack([(eps, 1, 0, t)], deembed=False)
        for name, m in (
                ('interface', model_of(1.0, [AIR]*2, (en.flat(Q, tri, 2), [PEN, gibc(0, 1, st)], up.astype(int)))),
                ('open sheet', model_of(1.0, [AIR], (en.flat(Q, tri[up], 2), gibc(0, 0, st))))):
            say('thin cap, level', lev, name, rel(rim._out(m)[0], E))


def deembed():
    k0, t = 1.3, 0.05
    for name, eps in (('sigma 100', 1 + 100j*mo.ETA0/k0), ('eps 4', 4.0)):
        st = mo.Stack([(eps, 1, 0, t)])
        ex = se.Layered(k0, [1.0, 1 - t], [AIR, (eps, 1), AIR], None, [PW]).far(RH)
        e = lambda r, z: rel(se.Layered(k0, [r], [AIR]*2, None, [PW], sheets={1: z}).far(RH), ex)
        say(name, 'mid, outer, de-embedded:', e(1 - t/2, st.z(k0)), e(1.0, st.z(k0)), e(1.0, st.z(k0, AIR)))


def mixed():
    PEN, PEC, PMC = (mo.Face(f, 0, 1) for f in ('PEN', 'PEC', 'PMC'))
    G = lambda a: gibc(0, 1, a*Z2)
    Q, t = icosphere(2)
    x, y, z = Q[t].mean(1).T
    lab = np.select([z > 0.3, z < -0.3], [1, 3]) + ((abs(z) > 0.3) & (np.arctan2(y, x) <= 0))
    S, F = en.flat(Q, t, 1), [PEN, PEC, G(5j), G(2000j), PMC]
    F1, e = optical([(S, F, lab)])
    parts = optical([(en.flat(Q, t[lab == k], 1), F[k]) for k in range(5)])[0]
    say('one interface against parts', rel(parts, F1), 'e', e)
    F0, Fp = ([PEN, PEC, f, G(2000j), PMC] for f in (G(1e-8j), PEC))
    say('GIBC 1e-8i against PEC', rel(optical([(S, F0, lab)])[0], optical([(S, Fp, lab)])[0]))
    for lev in (1, 2, 3):
        Q, t = icosphere(lev)
        up = (Q[t].mean(1)[:, 2] > 0).astype(int)
        say('PEC | GIBC 2000i film, level', lev, 'e', optical([(en.flat(Q, t, 1), [PEC, G(2000j)], up)])[1])


def exact(lay, core=None, src=PW):
    """Series of the layers inside r 1, on a core or with air inside; k0 1.3."""
    r, med = 1 - np.cumsum([0] + [q[3] for q in lay]), [AIR] + [(q[0] + 1j*q[2]*mo.ETA0/1.3, q[1]) for q in lay]
    return se.Layered(1.3, r, med + [AIR]*(core is None), core, [src]).far(RH)


class NpolCore(se.Layered):
    """Impedance core zs; its TM orders see Eq. npol of a thin coat on PEC: zs + i eta0 t/eps n (n + 1)/k0."""

    def __init__(self, t_eps, zs):
        self.t_eps = t_eps
        super().__init__(1.3, [1.0], [AIR], 'ibc', [PW], zs=zs)

    def _rows(self, n):
        te, z = super()._rows(n)[0], self.zs
        self.zs = z + 1j*mo.ETA0*self.t_eps*n*(n + 1)/self.k0
        tm = super()._rows(n)[1]
        self.zs = z
        return te, tm


def npol():
    k0, S, S3 = 1.3, surface('curved', 1, 2), surface('curved', 1, 3)
    dip = mo.Dipole([0.2, 0.1, 0.3], [1, 0, 1], 'e', 1/mo.ETA0, region=1)
    e2 = 2 + 0.2j
    for lay, src in (((e2, 1, 0, .05), PW), ((e2, 1, 0, .01), PW), ((4, 1, 0, .05), PW), ((1, 4, 0, .05), PW),
                     ((1, 4, 0, .01), PW), ((1, 1, 3, .03), dip)):
        st, ex = mo.Stack([lay]), exact([lay], src=src)
        mom = [rel(far(k0, [AIR]*2, (s, gibc(0, 1, st)), src), ex) for s in (S, S3)]
        mom += [] if src is dip else ['open', rel(far(k0, [AIR], (S, gibc(0, 0, st))), ex)]
        say('shell', lay, 'TL', rel(sheet_series(st.z(k0, AIR), src), ex), 'MoM p 2, 3', *mom)
    for lay in ([(e2, 1, 0, .05)], [(e2, 1, 0, .02)], [(1, 4, 0, .05)], [(12, 1, 0, .2)],
                [(1, 1, 1e3, .001), (1.5, 1, 0, .08)]):
        st, ex = mo.Stack(lay, 'PEC'), exact(lay, 'pec')
        thin = [] if len(lay) > 1 else ['series + Eq. npol', rel(NpolCore(lay[0][3]/lay[0][0], st.zs(k0)).far(RH), ex)]
        F = far(k0, [AIR], (S, gibc(0, -1, st)))
        say('on PEC', lay, 'TL', rel(ibc_series(st.zs(k0)), ex), 'MoM', rel(F, ex), *thin)


def ibc():
    k0, coat, thin = 1.3, (2 + .2j, 1, 0, .05), mo.Stack([(1, 1, 100, .01)]).z(1.3, AIR)
    two, one = mo.Stack([(6, 2, 0, .08), (1, 1, 300, .004)]).z(k0, AIR), np.ones((2, 2))
    ref = sheet_series(two)
    for name, minus, law, F in (('IBC 150-150i', -1, 150 - 150j, ibc_series(150 - 150j)),
                                ('GIBC sigma 100', 1, thin, sheet_series(thin)),
                                ('GIBC coat', 1, mo.Stack([coat]), exact([coat])),
                                ('IBC coat on PEC', -1, mo.Stack([coat], 'PEC'), exact([coat], 'pec')),
                                ('open sheet 200', 0, 200*one, sheet_series(200*one)),
                                ('open sheet Stack', 0, two, ref)):
        e = [rel(far(k0, [AIR]*2, (surface('curved', lev, 2), gibc(0, minus, law))), F) for lev in (1, 2)]
        say(name, 'levels 1, 2:', *e)
    e = [rel(far(k0, [AIR], (surface('flat', lev, 1), gibc(0, 0, two))), ref) for lev in (1, 2, 3)]
    say('open sheet Stack, flat p 1, levels 1, 2, 3:', *e)
    say('one-J model', rel(sheet_series(two[0, 1]*one), ref))


def gapform():
    """Cap rows; patch rows with the film in place of the PEC."""
    sys.path.insert(0, os.path.join(HERE, os.pardir, 'patch'))
    import inset
    Q, t = octasphere(2)
    cap, pole = (Q[t].mean(1)[:, 2] > 0).astype(int), int(np.argmax(Q[:, 2]))
    a, b = Q[pole], Q[[i for i in np.unique(t[(t == pole).any(1)]) if i != pole][0]]
    d, w = mo.directions()
    for name, face in (('PEC', mo.Face('PEC', 0, 1)), ('mean + sheet', gibc(0, 1, 1e-6*np.eye(2)))):
        metal = mock.patch.object(inset, 'conductor', lambda copper=0.0, f=face: f)
        with metal, mock.patch.object(sheets, 'CSHEET', 0.0):
            g = mo.Gap(a, b, np.cross(a + b, b - a)/np.linalg.norm(np.cross(a + b, b - a)))
            m = model_of(1.0, [AIR, (2.5, 1)], (en.flat(Q, t, 3), [mo.Face('PEN', 0, 1), face], cap))
            x = en.solve(m.fill(), m.rhs([g]))
            rad = float(w @ (abs(m.far(x, d, 0, 0, 0, [g]))**2).sum(1)/(2*mo.ETA0))
            say(name, 'cap: P_rad', rad, 'P_rad/P_in %.3f' % (rad/(0.5*m.current(x, g).real)))
            for cell in (2.0, 1.0):
                r = inset.run(cell)[0]
                say(name, 'patch cell', cell, 'Y_in [mS] {:.2f}'.format(r['yin']), 'sum %.3f' % (r['rad'] + r['sub']))


def cv_mie():
    """Curved PEC sphere, k0 a 4.5: e_dB of Eq. benchErr on the cuts of icosphere.py; field inside at three points."""
    import mie
    d, e = mo.frame(0, 0, 0)
    rhat, uhat = mie.cuts(np.stack([e, np.cross(d, e), d]))
    Fm, pw = np.concatenate(mie.far_field(4.5, mie.TH, 1.0)), mo.PlaneWave(d, e)
    X = np.array([[0, 0, 0], [0.3, 0.2, 0.1], [0, 0, -0.5]])
    for lev, p in itertools.product((1, 2), (1, 2, 3)):
        for ie in ('EFIE', 'MFIE', 'CFIE'):
            m = model_of(4.5, [AIR], (surface('curved', lev, p), mo.Face('PEC', 0, -1, ie, 0.5)))
            x = en.solve(m.fill(), m.rhs([pw]))
            db = 20*np.log10(np.abs(np.einsum('dc,dc->d', uhat, m.far(x, rhat)))/np.abs(Fm))
            size = lambda v: np.linalg.norm(v, axis=1)
            E = [(size(t)/size(i)).max() for t, i in zip(m.fields(x, X, 0, [pw]), pw.field(m.k[0], m.eta[0], X))]
            say('level', lev, 'p', p, ie, 'N', m.N, 'e_dB %.5f' % np.sqrt(np.mean(db**2)), 'inside', float(max(E)))


def cv_coatf():
    """coated.json, level 1, curved: film thickness; source beside a vertex; fast preset.  Far error over the sphere."""
    import layered
    base = json.load(open(os.path.join(HERE, os.pardir, 'sphere', 'coated.json')))

    def run(p, d=0.02, phi=0.0, order=0, geo='curved'):
        s = copy.deepcopy(base)
        s.update(p=p, geo=geo, order=order)
        s['layers'][0]['r'], s['layers'][1]['r'], s['sources'][0]['phi'] = 1 + d/2, 1 - d/2, phi
        r = layered.LayeredSphere(s).run()
        return r['far'], r['times']['fill']
    gaps = 0.08, 0.04, 0.02, 0.01, 0.005
    for geo, p in itertools.product(('flat', 'curved'), (1, 2)):
        say(geo, 'p', p, 'd/a', *map(str, gaps), ':', *(run(p, d, geo=geo)[0] for d in gaps))
    say('p 2, source at phi 0.3 rad', run(2, phi=np.degrees(0.3))[0])
    for geo, p in itertools.product(('flat', 'curved'), (1, 2)):
        (e0, t0), (e1, t1) = run(p, geo=geo), run(p, order=-1, geo=geo)
        say(geo, 'p', p, 'frozen, fast: %.4e %.4e' % (e0, e1), 'fill time ratio %.2f' % (t0/t1))


def hermite():
    """Rows STL of the sphere: radius error of the facets and nodes; far error over the sphere (test_mesh)."""
    sys.path.insert(0, os.path.join(HERE, os.pardir, 'mesh_core'))
    import test_mesh as tm
    ref = tm.mie()
    for lev, n in ((2, 6), (3, 9)):
        Q, t = icosphere(lev)
        say('STL level', lev, 'facets', len(t), 'facet sag', float(1 - np.linalg.norm(Q[t].mean(1), axis=1).min()))
        for name in ('stl', 'hermite', 'snap'):
            face = dict(plus='o', minus='i', **(dict(snap=dict(sphere=[0, 0, 0, 1.0])) if name == 'snap' else {}))
            spec = dict(stl='s.stl', k0=2.0, n=n, p=2, curved=True, mid='stl' if name == 'stl' else 'hermite',
                        faces=dict(s=face), regions=[dict(name='o', eps=1), dict(name='i', eps=2.5)])
            with tempfile.TemporaryDirectory() as d:
                tm.me.write_stl(os.path.join(d, 's.stl'), dict(s=Q[t]))
                c, _ = tm.me.mesh(spec, d)
            r = np.linalg.norm(np.vstack([c.P, c.mid.reshape(-1, 3)]), axis=1)
            e = float(tm.error(tm.far(c)[1], ref))
            say(' ', name, 'n', n, 'triangles', len(c.T), 'radius', float(abs(r - 1).max()), 'far', e)


def _peak(threads, k0, media, geo, level, p, args):
    """(N, peak MB) of fill and solve in this process."""
    import resource
    en.threads(threads)
    m = model_of(k0, media, (surface(geo, level, p), mo.Face(*args[:-1], law=args[-1])))
    en.solve(m.fill(), m.rhs([PW]))
    return m.N, resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024


def enginecost():
    """Peak memory; one process per case."""
    film, coat, one, two = mo.Stack([(1, 1, 100, 0.01)]), mo.Stack([(4, 1, 0, 0.03)]), [AIR], [AIR, (2.5, 1)]
    for case in ((2.0, one, 'flat', 3, 2, ('PEC', 0, -1, 'EFIE', None)),
                 (2.0, one, 'flat', 3, 2, ('PEC', 0, -1, 'CFIE', None)),
                 (2.0, two, 'flat', 3, 2, ('PEN', 0, 1, None)), (2.0, two, 'curved', 2, 2, ('PEN', 0, 1, None)),
                 (2.0, one, 'curved', 2, 3, ('PEC', 0, -1, 'EFIE', None)),
                 (1.3, one, 'flat', 3, 2, ('GIBC', 0, -1, 'CFIE', 150 - 150j)),
                 (1.3, one*2, 'flat', 3, 1, ('GIBC', 0, 1, 'EFIE', film)),
                 (1.3, one*2, 'flat', 3, 2, ('GIBC', 0, 1, 'PS', coat)),
                 (1.3, one, 'flat', 3, 2, ('GIBC', 0, 0, film))):
        with multiprocessing.get_context('spawn').Pool(1) as pool:
            N, mb = pool.apply(_peak, (en.threads(), *case))
        say(*case[2:5], *case[5][:-1], 'N', N, 'Z %.0f MB, peak %.0f MB' % (16*N*N/2**20, mb))


def fastbox():
    """Box rows: 1 x 1 x 0.02 wavelengths, 13 x 13 x 1 cells, 1 thread, least time of 3; entry error against frozen."""
    n, h = 13, 0.02
    i, j = (v.ravel() for v in np.mgrid[:n, :n])
    quads = []                                                   # corners (cell, 4, 3), normal out
    for a, b in ((1, 1), (0, 0)):                                # top, bottom; then the four walls
        q = np.stack([np.stack([i + u, j + v, 0*i + a], 1) for u, v in ((0, 0), (1, 0), (1, 1), (0, 1))], 1)
        quads.append(q if b else q[:, ::-1])
    m = np.arange(n)
    for axis, side in ((0, 0), (0, n), (1, 0), (1, n)):
        q = np.zeros((n, 4, 3), int)
        q[:, :, axis], q[:, :, 1 - axis] = side, np.stack([m, m + 1, m + 1, m], 1)
        q[:, 2:, 2] = 1
        quads.append(q if (axis == 0) != (side == 0) else q[:, ::-1])
    q = np.vstack(quads)
    P, t = np.unique(q[:, [0, 1, 2, 0, 2, 3]].reshape(-1, 3), axis=0, return_inverse=True)
    S = en.flat(P*[1/n, 1/n, h], t.reshape(-1, 3), 1)
    for ops in ('L', 'K', 'LK'):
        r = {}
        for order in (0, -1):
            sec = []
            for _ in range(3):
                Z = np.zeros((S.N, S.N), complex, order='F')
                sec.append(en.block(Z, S, S, 2*np.pi, order, nthreads=1, **{o: 1 for o in ops})[0])
            r[order] = Z, 1e6*min(sec)/S.nt**2
        say('box', ops, 'N', S.N, 'us per pair', r[0][1], r[-1][1], 'entry',
            float(abs(r[-1][0] - r[0][0]).max()/abs(r[0][0]).max()))


def faststress():
    """Plate rows: PEC, 1 x 1 wavelength, EFIE, 1 thread; error and RCS (RMS dB, 1 degree cuts) against order 32."""
    th = np.radians(np.r_[0:90, 91:181])
    cuts = np.vstack([np.stack([np.sin(th)*c, np.sin(th)*s, np.cos(th)], 1) for c, s in ((1, 0), (0, 1))])
    for nx, ny in ((10, 100), (5, 200)):
        x, y = np.meshgrid(np.linspace(0, 1, nx + 1), np.linspace(0, 1, ny + 1), indexing='ij')
        q = np.arange((nx + 1)*(ny + 1)).reshape(nx + 1, ny + 1)
        a, b, c, d = (v.ravel() for v in (q[:-1, :-1], q[1:, :-1], q[1:, 1:], q[:-1, 1:]))
        tri = np.vstack([np.stack([a, b, c], 1), np.stack([a, c, d], 1)])
        S = en.flat(np.stack([x.ravel(), y.ravel(), 0*x.ravel()], 1), tri, 1)
        m, r = model_of(2*np.pi, [AIR], (S, mo.Face('PEC', 0, 0))), {}
        for order in (32, 0, -1):
            Z = m.fill(order, 4 if order == 32 else 1)
            us, x = 1e6*m.sec[0]/S.nt**2, en.solve(Z.copy(order='F'), m.rhs([PW]))
            r[order] = Z, us, 10*np.log10((abs(m.far(x, cuts))**2).sum(1))
        (Zt, _, dt), top = r[32], abs(r[32][0]).max()
        for order in (0, -1):
            Z, us, db = r[order]
            say(nx, 'x', ny, 'order', order, 'N', m.N, 'us per pair', float(us), 'entry', float(abs(Z - Zt).max()/top),
                'RCS %.4f dB' % np.sqrt(np.mean((db - dt)**2)))


def metaljunc():
    """Rows of junction.py: far error of the cut and the uncut sphere, junction term, reciprocity error."""
    import junction as ju
    w = mo.directions()[1]
    for curved, p, lev in ((0, 1, 2), (0, 1, 3), (1, 2, 1), (1, 2, 2), (1, 2, 3)):
        for core, ie in (('pec', 'EFIE'), ('pec', 'MFIE'), ('pec', 'CFIE'), ('ibc', 'EFIE'))[:1 if lev*p == 6 else 4]:
            c, u = (ju.run(lev, p, bool(curved), core, core_ie=ie, cut=cut) for cut in (True, False))
            say('curved' if curved else 'flat', 'p', p, 'level', lev, core, ie, 'N', c['N'], 'far', c['far'],
                'uncut', u['far'], 'cut - uncut', float(se.far_error(c['F'], u['F'], w)), 'rec', c['rec'])


def junction():
    """Row of the 8 octants: far field against the uncut sphere; eight media: optical theorem, reciprocity."""
    w, dirs = mo.directions()[1], mo.directions()[0]

    def run(lev, p, curved, ie, cut=True):
        return solve(oc.build(2.0, 2.5, lev, p, curved, ie, cut), [mo.PlaneWave(*SIDE.values())], dirs)[1]
    for curved, p, levels, ies in ((False, 1, (1, 2, 3), ('PMCHWT', 'PS', 'CPS')), (True, 2, (1, 2), ('PMCHWT', 'PS'))):
        for lev in levels:
            uncut = run(lev, p, curved, 'PMCHWT', False)
            e = [float(se.far_error(run(lev, p, curved, ie), uncut, w)) for ie in ies]
            say('octants,', 'curved' if curved else 'flat', 'p', p, 'level', lev, *ies, 'against uncut:', *e)
    e = theorems(oc.build(2.0, [2, 3, 4, 5, 2.5, 3.5, 4.5, 6], 2), 2.0)
    say('octants, eps 2 to 6, level 2: optical theorem, reciprocity', *map(float, e))


TABLES = {f.__name__.replace('_', '-'): f for f in (
    cv_mie, cv_coatf, enginecost, psmix, psres, rimrow, ibcrow, ifimp, deembed, mixed, npol, ibc, gapform, hermite,
    faststress, fastbox, metaljunc, junction)}

if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('table', nargs='*', default=['deembed'], metavar='LABEL', help='all, or: ' + ', '.join(TABLES))
    ap.add_argument('--threads', type=int, default=0, help='0: OMP_NUM_THREADS or all cores')
    a = ap.parse_args()
    if set(a.table) - {'all', *TABLES}:
        ap.error('labels: all, ' + ', '.join(TABLES))
    en.threads(a.threads)
    for name in TABLES if 'all' in a.table else a.table:
        t0 = time.time()
        TABLES[name]()
        say('%s: %.0f s\n' % (name, time.time() - t0))
