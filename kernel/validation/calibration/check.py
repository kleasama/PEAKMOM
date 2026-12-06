"""Checks of calib.py: populations and their cells, angles, the exact distance, (6.3)-(6.7), lookup, far and touching
tables on their pairs, emulation; the far tables of far.npz rebuilt and on a held-out seed.

    python check.py        exit 1 on a failed check
"""
import os
import sys
import tempfile

import numpy as np

import calib as c

pm, st = c.pm, c.st
FAILED = []


def ok(cond, what):
    print(('ok      ' if cond else 'FAILED  ') + what)
    FAILED.extend([] if cond else [what])


def refused(key, vt, vs, k):
    try:
        c.calibrate({key: (vt, vs, k)}, np.random.default_rng(0))
    except ValueError:
        return True
    return False


def turn(V, a, t):
    """Points V turned by t about the unit axis a through the origin."""
    return V*np.cos(t) + np.cross(a, V)*np.sin(t) + np.outer(V @ a, a)*(1 - np.cos(t))


vt, vs = c.far_pop(1, 200, 0.25)
g = c.geom(vt, vs)
ok(np.abs(g['rs'] - 0.25).max() < 1e-12 and np.abs(g['dm'] - 1).max() < 1e-12 and not g['nsh'].any(),
   'far pairs at r_s 0.25, d_m 1')
ok(all(st.tri_dist(a, b) >= r for a, b, r in zip(vt, vs, g['rs'])), 'r_s below the gap ratio')
a, b = c.far_pop(7, 5, 1.0)
ok((a == c.far_pop(7, 5, 1.0)[0]).all() and (b == c.far_pop(7, 5, 1.0)[1]).all() and
   not (a == c.far_pop(8, 5, 1.0)[0]).all(), 'populations a function of their seed')
gt, kr = c.geom(*c.far_pop(2, 100, 1.0, thin=True)), c.geom(*c.far_pop(3, 100, 1.0))['kappa']
ok(gt['kappa'].min() >= c.THIN_COND and gt['kappa'].max() <= c.KAPPA_MAX and kr.max() < c.THIN_COND and
   np.abs(gt['rs'] - 1).max() < 1e-12, 'kappa classes, thin pairs at r_s 1')
ok(np.abs(c.geom(*c.adversarial(0.5))['rs'] - 0.5).max() < 1e-12, 'adversarial families at r_s 0.5')
for n, route in ((3, 'self'), (2, 'edge'), (1, 'vertex')):
    vt, vs = c.touch_pop(4, 40, route, 5, 15, thin=n == 2)
    ang = [c.angle(x, y) for x, y in zip(vt, vs)] if n < 3 else [5]
    ok((c.geom(vt, vs)['nsh'] == n).all() and 5 <= min(ang) and max(ang) < 15, f'{route} pairs at angles 5-15')
T = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0.0]])
S = np.array([[[1, 0, 0], [0, 0, 0], [0.5, -1, 0]], [[1, 0, 0], [0, 0, 0], [0.5, 0, 1]],
              [[0, 0, 0], [np.cos(-np.pi/6), np.sin(-np.pi/6), 0], [0, -1, 0]], [[0, 0, 0], [1, 1, 1], [1, 1, 2]],
              [[0, 0, 0], [1, 1, 1], [1, 1, -1.0]]])
ok(np.abs(np.subtract([c.angle(T, x) for x in S], [180, 90, 30, np.degrees(np.arctan(np.sqrt(0.5))), 0])).max() < 1e-12
   and c.geom(np.tile(T, (5, 1, 1)), S)['nsh'].tolist() == [2, 2, 1, 1, 1],
   'angles and shared vertices: flat, folded, apart, above, crossing')
U, S = np.array([[0.2, 0.1, 0], [0.9, 0.3, 0], [0.4, 0.7, 0]]), np.array([[0, 0, 0], [0.8, 0.2, 0], [0.3, 0.5, 0]])
x = np.array([U + [0, 0, h] for h in (0, 1e-10, 1.25e-6, 5e-6)] +
             [U[0] + turn(U - U[0], (0, 1, 0), f) for f in (1e-6, 0.1, 1)] +
             [turn(S, (np.cos(1.75), np.sin(1.75), 0), t) for t in (1e-9, 1e-6, 1e-3, 0.05, 0.2)] + [U + [0, 0, 2]])
full = dict(order=np.ones(c.SHAPE, int), est=np.ones(c.SHAPE))
ok(all((c.lookup(full, np.tile(T, (13, 1, 1)), x, 2.4, tol, ops)[0] > 0).tolist() == 11*[False] + 2*[True]
       for tol in (1e-3, 1e-4, 1e-6, 1e-8) for ops in (pm.L, c.ALL)),
   'B37: overlaps, lifts to 5e-6 d, contacts and lifts at a shared vertex to 1.9 deg outside the domain at every row; '
   'the far and 7.5 deg controls inside')

ref = {x: np.full((1, 3, 3), v) for x, v in (('L', 1.0), ('nL', 1e-4), ('K', 1e-2))}
e = c.err({x: ref[x] + d for x, d in (('L', 1e-9), ('nL', 1e-6), ('K', 2e-6))}, ref)
ok(np.allclose([e['L'][0], e['all'][0]], [1e-9, 1e-3], rtol=1e-6, atol=0), '(6.3) on known blocks, nL at the floor')
cm = 10.0**-np.arange(24.0)
ok(c.least(cm, 3, 3) == 4 and c.least(cm, 3, 3, start=6) == 6 and c.least(cm, 30, 3) is None,
   '(6.5) on a known maximum')
rng = np.random.default_rng(0)
ok(np.isclose(c.margin([np.array([cm, cm*np.arange(1, 25)])], rng), 9.91) and
   c.margin([np.tile(cm, (10, 1))], rng) == 3, '(6.7) on known halves: Q99 of the ratios above the floor, else 3')
x = c.maxima({(0, 0, 0, 2, 0): dict(L=np.array([cm, cm[::-1]]), all=np.array([2*cm, cm]), ref=np.array([1e-9, 1e-7]))})
ok(x.keys() == {(0, 0, 0, 0, 2, 0), (0, 1, 0, 0, 2, 0)} and (x[0, 0, 0, 0, 2, 0][0] == np.maximum(cm, cm[::-1])).all()
   and (x[0, 1, 0, 0, 2, 0][0] == 2*cm).all() and x[0, 0, 0, 0, 2, 0][1] == x[0, 1, 0, 0, 2, 0][1] == 1e-7,
   'cell maxima (6.4) by family and the largest reference error from the curves')
t = c.build({(0, 0, 0, 0, 2, 0): (cm, 0.0), (0, 0, 0, 0, 2, 1): (10*cm, 1e-7)}, 3.0)
ok(t['order'][0, :, 0, 0, 0, 2, :2].tolist() == [[8, 8], [9, 9], [0, 0], [0, 0]] and
   t['est'][0, 0, 0, 0, 0, 2, :2].tolist() == [3*cm[5], 30*cm[5]],
   'orders raised to non-increasing in r_s, certified where the reference or a farther cell fails')
w = np.full((2,) + c.SHAPE, np.nan)
w[:, 0, :2, 0, 0, 0, 2, 0] = [[7e3, 9e3], [8e3, 8e3]]
p = c.price(t, w)
ok(p['order'][0, :2, 0, 0, 0, 2, :2].tolist() == [[8, 8], [0, 9]] and p['est'][0, 1, 0, 0, 0, 2, 0] == 0 and
   p['est'][0, 1, 0, 0, 0, 2, 1] == t['est'][0, 1, 0, 0, 0, 2, 1] and t['order'][0, 1, 0, 0, 0, 2, 0] == 9 and
   p['w'] is w, 'the cost rule: a cell costlier than certified on the certified route; cheaper or not priced, kept; '
   'its prices kept')
syn = c.build({(0, 0, kp, ls, kd, ax): (10.0**(kp + 2*ls + kd + 6 - ax - np.arange(24.0)), 0.0)
               for kp, ls, kd, ax in np.ndindex(2, 3, 9, 7)}, 3.0)
P = {(0, 0): c.far_pop(50, 1, 0.3), (0, 3): c.far_pop(51, 1, 2.5), (1, 1): c.far_pop(52, 1, 0.6, thin=True),
     (1, 2): tuple(x[:1] for x in c.adversarial(1.5))}
K = {(0, 2): 1.0, (0, 7): 30.0, (1, 8): 50*np.exp(0.05j), (2, 2): 1.2*np.exp(0.2j)}
thin = np.array([[[3, 0, 0], [4, 0, 0], [3.5, 2.5e-4, 0]]])
out = [c.lookup(syn, a, b, k, tol)[0][0] for a, b, k, tol in
       ((*c.far_pop(53, 1, 0.1), 1.0, 1e-3), (*P[0, 0], 1.0, 1e-9), (*P[0, 0], 61.0, 1e-3),
        (*P[0, 0], np.exp(0.6j), 1e-3), (P[0, 3][0], thin, 1.0, 1e-3))]
ok(all(c.lookup(syn, *P[kp, ax], K[ls, kd], 1e-3)[0][0] == c.STEPS[0][kp + 2*ls + kd + 10 - ax]
       for kp, ax in P for ls, kd in K) and not any(out),
   'cells by kappa class (the needle thin), loss, kappa_d and r_s; certified at r_s 0.1, tol 1e-9, kappa_d 61, loss '
   '0.56, kappa 4e3')
with np.errstate(over='ignore'):
    a, b = P[0, 0][0], P[0, 0][1] + [1e155, 0, 0]
    ok(c.lookup(syn, a, b, 1.0, 1e-3)[0][0] > 0 and c.emulate(syn, a, b, 1.0, 1e-3)['status'][0] == 3,
       "the kernel's status kept in a cell: 3 for a pair 1e155 diameters apart")

far, fm = c.calibrate({(0, 0, 0, kd, ax): (*c.far_pop(10 + ax, 100, rs), k) for kd, k in ((2, 1.4), (6, 22.4))
                       for ax, rs in enumerate(c.RS[:3])}, np.random.default_rng(0))
o = far['order'][0, :, :, 0, 0][:, :, [2, 6], :3]
ok((o > 0).all() and (np.diff(o, axis=3) <= 0).all() and (np.diff(o, axis=0) >= 0).all() and
   (o[:, 1] >= o[:, 0]).all() and (o[:, :, 1] >= o[:, :, 0]).all(),
   'far orders non-increasing in r_s, non-decreasing in the row, family and kappa_d')
with tempfile.TemporaryDirectory() as d:
    c.save(os.path.join(d, 'far.npz'), far, fm, '0123abc', seeds=np.arange(10, 13))
    t, ms, meta = c.load(os.path.join(d, 'far.npz'))
ok(t.keys() == far.keys() and all((t[x] == far[x]).all() for x in far) and ms.keys() == fm.keys() and
   all(ms[key].keys() == fm[key].keys() and all((ms[key][x] == fm[key][x]).all() for x in fm[key]) for key in fm) and
   str(meta['commit']) == '0123abc' and tuple(meta['version']) == pm.version() and
   str(meta['dll']) == os.path.basename(pm.dll_path) and
   str(meta['numpy']) == np.__version__ and f'{os.cpu_count()} CPU' in str(meta['host']) and
   (meta['seeds'] == np.arange(10, 13)).all() and
   all((c.build(c.maxima(ms), t['zeta'])[x] == far[x]).all() for x in ('order', 'est')),
   'table, curves and meta saved and loaded; the table rebuilt from its curves')
a, b = c.far_pop(60, 5, 0.25*(1 - 1e-12))
k = 1.4*(1 + 1e-12)*np.exp(1j*np.arcsin(0.1*(1 + 1e-12)))
ok(not refused((0, 0, 1, 2, 0), a, b, k) and refused((0, 0, 1, 2, 0), a, b, k*(1 + 1e-6)) and
   refused((0, 0, 0, 2, 0), *c.far_pop(61, 5, 0.2), 1.4) and
   all(refused(key, a, b, k) for key in ((1, 0, 1, 2, 0), (0, 1, 1, 2, 0), (0, 0, 2, 2, 0), (0, 0, 1, 3, 0),
                                         (0, 0, 1, 2, 1))),
   'populations 1e-12 past their corners kept; 1e-6 past, below r_s 0.25 or in another cell refused')
vt, vs = (np.concatenate(x) for x in zip(*(c.far_pop(20 + i, 30, rs) for i, rs in enumerate((0.3, 0.45, 0.7, 1.9)))))
good = True
for kd in (0.8, 1.39, 15.0, 22.3):
    for ops, fam in ((pm.L, 'L'), (c.ALL, 'all')):
        ref = pm.tested_pairs(vt, vs, kd, ops=ops, fixed_order=40)
        for tol in (1e-3, 1e-4, 1e-6, 1e-8):
            out = c.emulate(far, vt, vs, kd, tol, ops)
            e = c.err(out, ref)[fam]
            good &= bool((e <= tol).all() and (e <= out['est']).all() and (out['status'] == 0).all())
ok(good, 'fresh far pairs inside the cells within tol and est at status 0')
order, est = c.lookup(far, vt, vs, 1.39, 1e-6)
out = c.emulate(far, vt, vs, 1.39, 1e-6)
ok(len(set(order)) > 1 and (out['est'] == est).all() and
   all((out['L'][order == n] == pm.tested_pairs(vt[order == n], vs[order == n], 1.39, fixed_order=int(n))['L']).all()
       for n in set(order)), 'emulated blocks those of their orders, est from the table')
r3, lo = far['order'].copy(), far['order'].copy()
r3[:, 0], lo[:, :, 1] = np.minimum(r3[:, 0], 1), lo[:, :, 0]
x = c.accept(dict(far, order=r3, est=far['est'] + 1), vt, vs, 1.39)
ok(not c.accept(far, vt, vs, 1.39).any() and x[0].all() and not x[1:].any() and
   c.accept(dict(far, est=far['est']*1e-9), vt, vs, 1.39)[:3].all(),
   'held out: no fresh pair fails the table; with row 3 at degree 1 every one fails tol there, none elsewhere; above '
   'the rounding floor (rows 3-6) every one fails est divided by 1e9')
a = c.accept(dict(far, order=lo), vt, vs, 1.39)
with np.errstate(over='ignore'):
    rej = c.accept(far, P[0, 0][0], P[0, 0][1] + [1e155, 0, 0], 1.0)
ok(not a[:, 0].any() and a[:, 1].any(1).all() and not c.accept(dict(far, order=r3), *c.far_pop(30, 10, 0.1), 1.39).any()
   and not c.accept(far, vt[::30], vs[::30], 61.0).any() and rej.all() and
   c.accept(syn, *c.far_pop(70, 1, 1000), 59*np.exp(0.1j))[:, 0].all(),
   'held out: at the L orders the all family fails at every row, L none; the certified route (r_s 0.1, kappa_d 61 at '
   'status 5) never; a pair rejected (1e155 apart) or with no finite error (underflow) always')
ok(all((c.emulate(far, a, b, k, 1e-6)[x] == d[x]).all() for a, b, k in ((*c.far_pop(30, 10, 0.1), 1.39),
       (vt[:10], vs[:10], 3.0)) for d in [pm.tested_pairs(a, b, k, tol=1e-6)] for x in d),
   'certified route at r_s 0.1 and in an unmeasured cell')

T = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0.0]])
S = np.array([T + [0.2, 0.1, 0.5], [[0.5, -1, 0.3], [0.5, 1, 0.3], [0.5, 0, 2]]])
vt, vs = c.far_pop(5, 100, 0.25)
g, s = c.gap(vt, vs), np.array([st.tri_dist(a, b) for a, b in zip(vt, vs)])
ok(np.allclose(c.gap(np.tile(T, (2, 1, 1)), S), [0.5, 0.3], rtol=1e-14, atol=0) and (g <= s).all() and
   (s/g).max() < 1.01 and (c.geom(vt, vs)['rs'] <= g).all(),
   'exact distance: a face, crossing edges; below the sampled distance, above r_s')
a, b = c.far_pop(6, 50, 0.5, exact=True)
ok(np.abs(c.gap(a, b)/c.geom(a, b)['dm'] - 0.5).max() < 1e-12 and (c.geom(a, b)['rs'] < 0.5).all(),
   'pairs at the exact gap ratio 0.5')
pop = [c.corner(key, 9, 5) for key in ((1, 2, 3, 1), (0, 0, 0, 6))]
ok([len(x[0]) for x in pop] == [7, 7] and all(
    o.all() and all((np.asarray(x) == y).all() for x, y in zip(cl, (0,) + key))
    for (cl, o), key in zip((c.cell(*x, 1e-9) for x in pop), ((1, 2, 3, 1), (0, 0, 0, 6)))),
   'corner populations in their cells, with the adversarial families of their class')

table, ms, meta = c.load(os.path.join(c.HERE, 'far.npz'))
re = c.price(c.build(c.maxima(ms), table['zeta']), table['w'])
ok(all((re[x] == table[x]).all() for x in ('order', 'est')) and table['zeta'] == meta['zeta'][-1] >= 3,
   'far table: (6.5) on its cell maxima at its margin, the cost rule on its prices')
fails, n = 0, 0
for ls, kd in np.ndindex(len(c.LOSS), len(c.KD)):
    rng = np.random.default_rng([5000, ls, kd])
    q = rng.uniform(c.LOSS[ls - 1], c.LOSS[ls]) if ls else 0.0
    for k, inner in ((c.KD[kd]*np.exp(1j*np.arcsin(c.LOSS[ls])), False),
                     (rng.uniform(c.KD[kd - 1] if kd else 0, c.KD[kd])*np.exp(1j*np.arcsin(q)), True)):
        vt, vs = (np.concatenate(x) for x in zip(*(
            c.far_pop(5000 + 2*np.ravel_multi_index((kp, ls, kd, ax), c.SHAPE[3:]) + inner, 2,
                      rng.uniform(c.RS[ax], (c.RS + (32,))[ax + 1]) if inner else c.RS[ax], kp == 1)
            for kp, ax in np.ndindex(2, len(c.RS)))))
        fails += c.accept(table, vt, vs, k).sum()
        n += len(vt)
ok(fails == 0, f'far table on a held-out seed: {n} pairs at the corners and inside their cells, no failure')

k = 1.4*(1 - 1e-12)
pops = {(r, 0, 0, 2, ax): (*c.touch_pop(40 + r, 30, route, 45, 90), k)
        for r, route, ax in ((1, 'vertex', 2), (2, 'edge', 2), (3, 'self', 0))}
touch = c.calibrate(pops, np.random.default_rng(0), zeta=3.0)[0]
good = True
for vt, vs, _ in pops.values():
    for ops, fam in ((pm.L, 'L'), (c.ALL, 'all')):
        ref = pm.tested_pairs(vt, vs, k, ops=ops, tol=1e-12)
        for tol in (1e-3, 1e-6, 1e-8):
            out = c.emulate(touch, vt, vs, k, tol, ops)
            e = c.err(out, ref)[fam]
            good &= bool((c.lookup(touch, vt, vs, k, tol, ops)[0] > 0).all() and (out['est'] <= tol).all() and
                         (3*e <= out['est']).all())
ok(good, 'touching tables hold their own pairs at a third of est')
sys.exit(1 if FAILED else 0)
