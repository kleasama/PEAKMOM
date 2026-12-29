"""Sphere benchmark wizard: build a layered sphere, run MoM and the exact series, plot RCS and near fields.
Units: GHz and mm; e^{-iwt} (loss: Im eps > 0).  Needs tkinter and matplotlib (the computation does not).

python3 wizard.py                         the window
python3 wizard.py --spec s.json --png r.png   no window: run the spec, save the plots
"""
import argparse
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import layered as la
import layered_plots as lp

C0 = 299792458.0
FORMS, GEOS, MATERIALS = ('EFIE', 'MFIE', 'CFIE'), ('flat', 'curved'), ('dielectric', 'pec', 'pmc', 'ibc')
DEFAULT = dict(freq=9.5, background=['1', '1'],
               layers=[dict(r=10.0, material='dielectric', eps='2.5', mu='1', level=2),
                       dict(r=6.0, material='pec', eps='1', mu='1', level=2)],
               form='CFIE', alpha=0.5, geo='flat', p=1, order=0, threads=0, grid=41, plane='xz',
               plane_wave=dict(on=True, theta=0.0, phi=0.0, pol=0.0),
               dipoles=[dict(kind='e', rho=8.0, phi=90.0, z=0.0, p='0,0,1', amp='1')])


def k0_of(freq_ghz):
    """Free-space wavenumber per mm."""
    return 2*np.pi*freq_ghz*1e9/C0/1e3


def sheet(text):
    """GIBC sheet on a layer surface: 'R' (ohm, resistive) or layers 'eps, mu, sigma [S/m], t [mm]; ...',
    first layer outside."""
    rows = [[complex(v) for v in q.split(',')] for q in str(text).split(';') if q.strip()]
    if len(rows) == 1 and len(rows[0]) == 1:
        return rows[0][0]
    if not all(len(q) == 4 for q in rows):
        raise ValueError('sheet: R, or eps, mu, sigma, t per layer')
    return dict(layers=[[e, m, s.real*1e-3, t.real] for e, m, s, t in rows], back=None)   # sigma in S/mm


def to_layered(g):
    """Wizard spec (GHz, mm, text values) to the layered.py spec."""
    layers = []
    for a in g['layers']:
        x = dict(r=float(a['r']), level=int(a['level']))
        if a['material'] == 'dielectric':
            x.update(eps=complex(a['eps']), mu=complex(a['mu']))
        else:
            x['material'] = a['material']
        if a['material'] == 'ibc':
            if not str(a.get('z', '')).strip():
                raise ValueError('IBC core: give Zs')
            x['z'] = complex(a['z'])
        if str(a.get('sheet', '')).strip():
            if a['material'] != 'dielectric':
                raise ValueError('sheet: dielectric layers only')
            x['sheet'] = sheet(a['sheet'])
        layers.append(x)
    src = []
    if g['plane_wave']['on']:
        pw = g['plane_wave']
        src.append(dict(type='plane', theta=float(pw['theta']), phi=float(pw['phi']), pol=float(pw['pol'])))
    for d in g['dipoles']:
        src.append(dict(type='dipole', kind=d['kind'], rho=float(d['rho']), phi=float(d['phi']), z=float(d['z']),
                        p=[complex(v) for v in str(d['p']).split(',')], amp=complex(d['amp'])))
    return dict(k0=k0_of(float(g['freq'])), background=[complex(v) for v in g['background']], layers=layers,
                form=g['form'], alpha=float(g['alpha']), geo=g['geo'], p=int(g['p']), order=int(g['order']),
                sources=src)


def compute(g, progress=print):
    """Runs MoM and series; returns plot data and errors."""
    t0 = time.perf_counter()
    ls = la.LayeredSphere(to_layered(g))
    progress('MoM fill and solve')
    m, x, times = ls.solve(int(g['threads']))
    out = dict(lp.views(ls, m, x, g['grid'], g['plane'], int(g['threads']), progress), times=times, unit='mm')
    out['rcs'] = bool(g['plane_wave']['on']) and not g['dipoles']
    out['total_s'] = time.perf_counter() - t0
    progress('done')
    return out


# ---- window (wizard_window.py: needs tkinter and matplotlib)

def window(spec=None, loop=True):
    """The wizard window on spec; loop False: return it without the event loop."""
    from wizard_window import Wizard
    w = Wizard(spec or DEFAULT)
    w.loop = loop
    if not loop:
        return w
    w.mainloop()


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--spec', help='wizard spec (JSON, GHz and mm); default: the built-in case')
    ap.add_argument('--png', help='no window: run the spec and save the three plots to this file')
    a = ap.parse_args(argv)
    g = dict(DEFAULT)
    if a.spec:
        with open(a.spec) as f:
            spec = json.load(f)
        if 'k0' in spec:
            ap.error(f'{a.spec} is a layered.py spec: python3 sphere/layered.py --spec {a.spec}')
        g.update(spec)
    if not a.png:
        window(g)
        return 0
    import matplotlib
    matplotlib.use('Agg')
    from matplotlib.figure import Figure
    res = compute(g, lambda m: None)
    fig = Figure(figsize=(12, 10), layout='constrained')
    sub = fig.subfigures(3, 1)
    for sf, v in zip(sub, ('far', 'line', 'map')):
        lp.plot(sf, res, v)
    fig.savefig(a.png, dpi=110)
    print(f"N {res['N']}, far error {res['far_err']:.2e}, near error {res['near_err']:.2e}, {res['total_s']:.1f} s")
    return 0


if __name__ == '__main__':
    sys.exit(main())
