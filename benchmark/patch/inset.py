"""Inset-fed patch antenna (PS-GIBC reference, example 1, system T): substrate box with PEC ground, patch, feed
line and wall strip; delta-gap port across the wall strip.  PMCHWT on the dielectric faces, 2-face EFIE on the
metal (mom_core Model interface), C engine fill, NumPy solve.  Lengths in mm; e^{-iwt}.

    python3 patch/inset.py                        cells 1 mm, k 0.195 /mm (9.30 GHz)
    python3 patch/inset.py --cell 1,0.5 --k 0.185,0.195,0.205 --png patch.png
    python3 patch/inset.py --cell 1,0.75,0.6,0.5,0.4 --png conv.png      mesh convergence (0.4 mm: 10 GB)
    python3 patch/inset.py --mesher gmsh          gmsh mesh by mesh_core, h = cell (needs gmsh)
    python3 patch/inset.py --report               PDF report (mom_core/report.py)
    python3 patch/inset.py --copper 0.035         copper 35 um (GIBC) instead of PEC
    python3 patch/inset.py --ie PS                PS rows on the dielectric faces (PEC metal; mom_core _jrows)
"""
import argparse
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, os.pardir, d) for d in ('mom_core', 'mesh_core')]
import engine as en                # noqa: E402
import model as mo                 # noqa: E402
import report as rp                # noqa: E402
import view                        # noqa: E402

BOX = (18.0, 16.0, 1.2)
EPS = 2.2*(1 + 0.02j)              # tan d 0.02, e^{-iwt}
SIGMA = 5.8e4                      # copper, S/mm (lengths in mm)
LINES = ((0, 5, 8, 15, 18), (0, 2, 6, 7, 9, 10, 14, 16), (0, 0.6, 1.2))     # metal edges, slots, cut
GAP = ((0, 7, 0.6), (0, 9, 0.6), (0, 0, 1))                               # a, b, nu
REF = {1.0: 13.68 - 13.01j, 0.5: 16.32 - 14.06j}             # reference Y_in [mS], system T, k 0.195, e^{-iwt}
SWEEP = (0.185, 0.19, 0.1925, 0.195, 0.1975, 0.2, 0.205)    # reference G [mS], system T, per cell size
REF_G = {1.0: (7.1, 13.6, 15.1, 13.7, 11.2, 9.2, 7.2), 0.5: (6.1, 12.3, 15.6, 16.3, 14.1, 11.3, 7.7)}


def grid(cell, wall=0.6):
    """Mesh lines through every feature line; each interval between them in equal cells of at most cell in x,
    y and wall in z (no slivers for any cell)."""
    out = []
    for step, need in zip((cell, cell, wall), LINES):
        out.append(np.unique(np.round(np.concatenate([np.linspace(a, b, int(np.ceil((b - a)/step - 1e-9)) + 1)
                                                      for a, b in zip(need[:-1], need[1:])]), 9)))
    return out


def metal(c):
    """Copper at the triangle centroids c (n, 3): ground, patch with the inset slots, feed line, wall strip."""
    x, y, z = c.T
    top = np.isclose(z, BOX[2])
    patch = (x > 5) & (x < 15) & (y > 2) & (y < 14) & ~((x < 8) & (((y > 6) & (y < 7)) | ((y > 9) & (y < 10))))
    line = (x < 5) & (y > 7) & (y < 9)
    return np.isclose(z, 0) | top & (patch | line) | np.isclose(x, 0) & (y > 7) & (y < 9)


def mesh(xs, ys, zs):
    """Closed box surface on the mesh lines: points P, triangles T (outward normals), copper mask.  Each cell
    is cut along its diagonal from (u0, v0) to (u1, v1) in the face axes (x, y), (y, z), (x, z)."""
    tri = []
    for ax, (us, vs) in enumerate(((xs, ys), (ys, zs), (xs, zs))):
        w = (2, 0, 1)[ax]                                         # normal axis
        for side, val in ((-1, 0.0), (1, (xs, ys, zs)[w][-1])):
            for i in range(len(us) - 1):
                for j in range(len(vs) - 1):
                    q = [(us[i], vs[j]), (us[i + 1], vs[j]), (us[i + 1], vs[j + 1]), (us[i], vs[j + 1])]
                    q = [np.insert(np.array(p, float), w, val) for p in q]
                    for t in ((q[0], q[1], q[2]), (q[0], q[2], q[3])):
                        if np.cross(t[1] - t[0], t[2] - t[0])[w]*side < 0:
                            t = (t[0], t[2], t[1])
                        tri.append(t)
    tri = np.array(tri)
    key, P = {}, []
    for q in tri.reshape(-1, 3):
        k = tuple(np.round(q, 9))
        if k not in key:
            key[k] = len(P)
            P.append(q)
    T = np.array([key[tuple(np.round(q, 9))] for q in tri.reshape(-1, 3)]).reshape(-1, 3)
    return np.array(P), T, metal(tri.mean(1))


def gmsh_case(cell=1.0, eps=EPS, k0=0.195, p=1, stl=2.0, copper=0.0):
    """Case by mesh_core: STL solids (box grid of stl mm) diel, cu and the wall strip below and above the cut
    (strip_lo, strip_hi); one interface; port between strip_lo and strip_hi (a Gap); h = cell on every face."""
    import mesh as me
    P, T, cu = mesh(*grid(stl))
    c = P[T].mean(1)
    strip = cu & np.isclose(c[:, 0], 0) & (c[:, 1] > 7) & (c[:, 1] < 9)
    part = dict(diel=~cu, cu=cu & ~strip, strip_lo=strip & (c[:, 2] < GAP[0][2]), strip_hi=strip & (c[:, 2] > GAP[0][2]))
    cond = dict(type='GIBC', law=dict(layers=[[1, 1, SIGMA, copper]], back=None)) if copper else dict(type='PEC')
    faces = {k: dict(dict(type='PEN') if k == 'diel' else cond, plus=0, minus=1, h=cell) for k in part}
    return me.solids({k: P[T[s]] for k, s in part.items()},
                     dict(k0=k0, p=p, regions=[dict(name='air', eps=1), dict(name='sub', eps=repr(eps))], faces=faces,
                          ports=[dict(name='gap', faces=['strip_lo', 'strip_hi'], nu=GAP[2])]))


def conductor(copper=0.0):
    """Metal face: PEC, or copper of thickness copper mm (GIBC, normal-incidence stack)."""
    if not copper:
        return mo.Face('PEC', 0, 1)
    return mo.Face('GIBC', 0, 1, law=mo.Stack([(1, 1, SIGMA, copper)]))


def build(cell=1.0, eps=EPS, k0=0.195, p=1, wall=0.6, mesher='grid', copper=0.0, ie='PMCHWT'):
    """Model (region 0 air, 1 substrate), gap, surface, copper mask (cells of cell mm, wall cells of wall mm;
    mesher 'grid' or 'gmsh'; copper thickness mm, 0: PEC; ie: rows of the dielectric faces, PMCHWT or PS)."""
    if mesher == 'gmsh':
        c = gmsh_case(cell, eps, k0, p, copper=copper)
        m, (g,) = c.model()
        S, cu = m.parts[0][0], c.label != [F['name'] for F in c.faces].index('diel')
    else:
        P, T, cu = mesh(*grid(cell, wall))
        S, g = en.flat(P, T, p), mo.Gap(*GAP)
        m = mo.Model(k0, [(1, 1), (eps, 1)])
        m.add(S, [mo.Face('PEN', 0, 1), conductor(copper)], cu.astype(int))
    faces = m.parts[0][1]
    faces[:] = [mo.Face('PEN', 0, 1, ie) if F.type == 'PEN' else F for F in faces]
    return m, g, S, cu


def substrate_loss(m, x, g, eps, n=(24, 20, 6), order=0, threads=0):
    """1/2 w Im(eps) e0 int |E|^2 dV in the substrate: Gauss n points per axis, E of the region-1 currents."""
    ax = [np.polynomial.legendre.leggauss(q) for q in n]
    pts = np.stack(np.meshgrid(*[(u + 1)/2*L for (u, _), L in zip(ax, BOX)], indexing='ij'), -1).reshape(-1, 3)
    w = np.einsum('i,j,k->ijk', *[v*L/2 for (_, v), L in zip(ax, BOX)]).ravel()
    E, _ = m.fields(x, pts, 1, [g], order, threads)
    return 0.5*m.k0*np.imag(eps)/mo.ETA0*(w @ (np.abs(E)**2).sum(1))


def run(cell=1.0, ks=(0.195,), eps=EPS, p=1, wall=0.6, order=0, threads=0, power=True, mesher='grid', copper=0.0,
        ie='PMCHWT'):
    """Y_in [mS], Z_in, S11 [dB, 50 ohm], power over input power (far-field radiated, substrate volume loss)
    per k; times."""
    en.threads(threads)                                  # engine and solve
    out = []
    for k0 in ks:
        t0 = time.time()
        m, g, S, cu = build(cell, eps, k0, p, wall, mesher, copper, ie)
        Z = m.fill(order, threads)
        t1 = time.time()
        b = m.rhs([g], order, threads)
        x = en.solve(Z, b)
        del Z
        t2 = time.time()
        I = m.current(x, g)
        zin = g.V/I
        pin = 0.5*np.real(g.V*np.conj(I))
        prad = psub = np.nan
        if power:
            rhat, w = mo.directions(16)
            prad = w @ (np.abs(m.far(x, rhat, 0, order, threads, [g]))**2).sum(1)/(2*mo.ETA0)
            psub = substrate_loss(m, x, g, eps, threads=threads)
        t3 = time.time()
        out.append(dict(cell=cell, p=p, eps=eps, copper=copper, ie=ie, k=k0, ghz=k0*299.792458/(2*np.pi), triangles=S.nt, N=m.N, yin=1e3/zin, zin=zin,
                        s11=20*np.log10(abs((zin - 50)/(zin + 50))), rad=prad/pin, sub=psub/pin,
                        fill_s=t1 - t0, solve_s=t2 - t1, post_s=t3 - t2, total_s=t3 - t0,
                        threads=en.threads(threads), model=m, surface=S, metal=cu, x=x))
    return out


def plot(fig, res):
    """Mesh of the last run (copper, dielectric) and Y_in against k per cell size, with the reference G."""
    r = res[-1]
    ax = fig.add_subplot(1, 2, 1, projection='3d')
    view.draw(ax, r['model'])
    ax.set_title(f"mesh, cells {r['cell']:g} mm: face 0 dielectric, face 1 copper", fontsize=9)
    ax.view_init(elev=35, azim=-125)
    g = fig.add_subplot(1, 2, 2)
    for i, c in enumerate(dict.fromkeys(q['cell'] for q in res)):
        q = [x for x in res if x['cell'] == c]
        k = [x['k'] for x in q]
        g.plot(k, [x['yin'].real for x in q], 'o-', color=f'C{i}', label=f'G, cells {c:g} mm')
        g.plot(k, [x['yin'].imag for x in q], 's--', color=f'C{i}', label=f'B, cells {c:g} mm')
        if c in REF_G and comparable(r):
            g.plot(SWEEP, REF_G[c], 'kx' if i == 0 else 'k+', label=f"reference G (T), {c:g} mm")
    g.set(xlabel='k [1/mm]', ylabel='Y_in [mS]', title='input admittance, e^{-iwt}')
    g.grid(alpha=0.3)
    g.legend(fontsize=8)


def comparable(r):
    """True if system T holds for run r: PEC, p 1, PMCHWT, the substrate of the reference."""
    return r['p'] == 1 and r['ie'] == 'PMCHWT' and not r['copper'] and bool(np.isclose(r['eps'], EPS))


def limit(h, y):
    """First-order limit: least-squares line y = y0 + a h, value at h = 0."""
    return np.polyfit(h, y, 1)[1]


def convergence(fig, res):
    """G and B against the cell size with the first-order limit of the 3 finest meshes and the reference T; run
    times against N."""
    h = np.array([r['cell'] for r in res])
    y = np.array([r['yin'] for r in res])
    o, k = np.argsort(h)[:3], res[0]['k']
    ref = comparable(res[0]) and np.isclose(k, 0.195)
    a = fig.add_subplot(1, 2, 1)
    for part, name, col in ((np.real, 'G', 'C0'), (np.imag, 'B', 'C1')):
        a.plot(h, part(y), 'o-', color=col, label=f'{name}, ours')
        y0 = limit(h[o], part(y[o]))
        a.plot([0, h[o].max()], [y0, y0 + np.polyfit(h[o], part(y[o]), 1)[0]*h[o].max()], ':', color=col,
               label=f'{name} limit {y0:.2f}')
        if ref:
            a.plot(list(REF), [part(v) for v in REF.values()], 'x', color='k', label=f"reference {name} (T)")
    if ref:
        a.axhline(18.97, color='k', lw=0.6, ls='--')
        a.axhline(-15.11, color='k', lw=0.6, ls='--', label="reference limits")
    a.set(xlabel='face cell [mm]', ylabel='Y_in [mS]', title=f"k {k:g} /mm ({k*299.792458/(2*np.pi):.2f} GHz), e^{{-iwt}}", xlim=(0, None))
    a.grid(alpha=0.3)
    a.legend(fontsize=7, ncol=2)
    t = fig.add_subplot(1, 2, 2)
    N = np.array([r['N'] for r in res])
    for key, mk in (('fill_s', 'o-'), ('solve_s', 's-'), ('post_s', '^-'), ('total_s', 'k.--')):
        t.loglog(N, [r[key] for r in res], mk, label=key[:-2])
    t.set(xlabel='unknowns N', ylabel='seconds', title=f"run times, {res[0]['threads']} threads")
    t.grid(alpha=0.3, which='both')
    t.legend(fontsize=8)


def sweeps(fig, res):
    """G and B against k, one curve per cell size, with the reference G (system T)."""
    cells = sorted({r['cell'] for r in res}, reverse=True)
    for j, (part, name) in enumerate(((np.real, 'G'), (np.imag, 'B'))):
        a = fig.add_subplot(1, 2, j + 1)
        for i, c in enumerate(cells):
            q = sorted((r for r in res if r['cell'] == c), key=lambda r: r['k'])
            col = f'C{i}'
            a.plot([r['k'] for r in q], [part(r['yin']) for r in q], 'o-', color=col, ms=4, label=f'{c:g} mm')
            if name == 'G' and c in REF_G and comparable(res[0]):
                a.plot(SWEEP, REF_G[c], 'x--', color=col, lw=0.8, label=f"reference T, {c:g} mm")
        a.set(xlabel='k [1/mm]', ylabel=f'{name} [mS]', title=f'{name} = {"Re" if j == 0 else "Im"} Y_in, e^{{-iwt}}')
        a.grid(alpha=0.3)
        a.legend(fontsize=8)


def curves(fig, res):
    """Figure of a list of runs: sweeps, convergence or, for one or two cell sizes, mesh and Y_in."""
    nc, nk = len({r['cell'] for r in res}), len({r['k'] for r in res})
    (sweeps if nc > 1 and nk > 1 else convergence if nc > 2 else plot)(fig, res)


def document(R, res):
    """Report of the runs res; mesh and current of the last one."""
    r = res[-1]
    for k, v in (('Y_in [mS]', f"{r['yin']:.2f}"), ('S11', f"{r['s11']:.2f} dB"), ('frequency', f"{r['ghz']:.3f} GHz"),
                 ('unknowns', r['N'])):
        R.key(k, v)
    R.section('Geometry and mesh')
    R.surface(r['model'], r['x'],
              f"Mesh (cells {r['cell']:g} mm) and electric current of the air region, k = {r['k']:g} /mm",
              [(r['surface'], 'dielectric', ~r['metal']), (r['surface'], 'metal', r['metal'])], 35, -125)
    R.model(r['model'])
    R.section('Results')
    R.table(('cell [mm]', 'k [1/mm]', 'GHz', 'N', 'Y_in [mS]', 'Z_in [ohm]', 'S11 [dB]', 'radiated', 'substrate'),
            [(f"{q['cell']:g}", f"{q['k']:.4f}", f"{q['ghz']:.3f}", q['N'], f"{q['yin']:.2f}", f"{q['zin']:.2f}",
              f"{q['s11']:.2f}", f"{q['rad']:.3f}", f"{q['sub']:.3f}") for q in res],
            'Port data and power over input power, time convention $e^{-i\\omega t}$')
    if len(res) > 1:
        fig = R.canvas(9, 3.6)
        curves(fig, res)
        R.figure(fig, 'Input admittance' + ('; reference: system T' if comparable(r) else ''))
    R.runtime([(f"{q['cell']:g} mm, k {q['k']:g}", q['N'], {s: q[s + '_s'] for s in ('fill', 'solve', 'post')})
               for q in res])


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--cell', default='1', help='face cells [mm], comma list (default 1; reference: 1, 0.5)')
    ap.add_argument('--k', default='0.195', help='wavenumbers [1/mm], comma list (default 0.195: 9.30 GHz)')
    ap.add_argument('--eps', type=complex, default=EPS, help='substrate eps_r (default 2.2 + 0.044j)')
    ap.add_argument('--p', type=int, default=1, help='basis degree (default 1)')
    ap.add_argument('--order', type=int, default=0, help='0 frozen orders, -1 fast preset')
    ap.add_argument('--threads', type=int, default=0, help='engine and solve threads (0: all)')
    ap.add_argument('--json', help='write results to this file')
    ap.add_argument('--no-power', action='store_true', help='skip the far-field and substrate power (faster)')
    ap.add_argument('--mesher', default='grid', choices=('grid', 'gmsh'), help='grid (default) or gmsh (needs gmsh)')
    ap.add_argument('--png', help='write mesh and Y_in to this file (needs matplotlib)')
    ap.add_argument('--copper', type=float, default=0.0, help='copper thickness [mm] (GIBC); 0: PEC (default)')
    ap.add_argument('--ie', default='PMCHWT', choices=('PMCHWT', 'PS'), help='rows of the dielectric faces')
    ap.add_argument('--max-ref', type=float, help='exit 1 when |Y_in/reference - 1| exceeds this (cells 1, 0.5 mm)')
    rp.option(ap, 'inset', phase=True)
    a = ap.parse_args(argv)
    R = rp.start(a.report, 'inset', 'Inset-fed patch antenna', argv, a.threads, phase=a.phase)
    print(en.thread_note(a.threads))
    res = [r for c in a.cell.split(',') for r in run(float(c), [float(k) for k in a.k.split(',')], a.eps, a.p,
                                                         order=a.order, threads=a.threads, power=not a.no_power,
                                                         mesher=a.mesher, copper=a.copper, ie=a.ie)]
    print("| cell [mm] | k [1/mm] | GHz | N | Y_in [mS] | ref. T | Z_in [ohm] | S11 [dB] | radiated | substrate "
          "| sum | fill s | solve s |\n" + '|---'*13 + '|')
    c = '{0.real:.2f}{0.imag:+.2f}j'.format
    bad = []
    for r in res:
        ref = REF.get(r['cell']) if np.isclose(r['k'], 0.195) and comparable(r) else None
        if a.max_ref is not None and ref is not None and abs(r['yin']/ref - 1) > a.max_ref:
            bad.append(r['cell'])
        print(f"| {r['cell']:g} | {r['k']:.4f} | {r['ghz']:.3f} | {r['N']} | {c(r['yin'])} "
              f"| {'' if ref is None else c(ref)} | {c(r['zin'])} | {r['s11']:.2f} | {r['rad']:.3f} | {r['sub']:.3f} "
              f"| {r['rad'] + r['sub']:.3f} | {r['fill_s']:.1f} | {r['solve_s']:.1f} |", flush=True)
    if a.json:
        keep = ('cell', 'k', 'ghz', 'triangles', 'N', 's11', 'rad', 'sub', 'fill_s', 'solve_s', 'post_s', 'total_s',
                'threads')
        with open(a.json, 'w') as f:
            json.dump([dict({k: r[k] for k in keep}, yin=[r['yin'].real, r['yin'].imag]) for r in res], f)
    if a.png:
        from matplotlib.figure import Figure
        fig = Figure(figsize=(12, 4.6), layout='constrained')
        curves(fig, res)
        fig.savefig(a.png, dpi=110)
    if R:
        document(R, res)
        R.write()
    if bad:
        sys.exit(f'Y_in off the reference at cells {bad} mm')
    return res


if __name__ == '__main__':
    main()
