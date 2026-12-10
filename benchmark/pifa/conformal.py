"""Conformal PIFA on a cylinder (geometry of benchmark/curved/pifa.py): PEC sheet, EFIE, 1 V delta-gap feed.
C engine (mom_core) fill and far field, NumPy solve, Matplotlib plots.  Flat and curved triangles.
Lengths in wavelengths (k = 2 pi); e^{-iwt}.

    python3 pifa/conformal.py                        flat and curved, size 0.06, p 1
    python3 pifa/conformal.py --p 1,2 --png pifa.png also mesh and gain cuts (needs matplotlib)
"""
import argparse
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, os.pardir, 'mom_core'), os.path.join(HERE, os.pardir, 'curved')]
import engine as en                # noqa: E402
import model as mo                 # noqa: E402
import pifa as geo                 # noqa: E402

K = 2*np.pi


def build(size, p=1, curved=True):
    """Engine surface, masks (nt,) of vertical (wall, strip) and raised triangles, vertices on the feed line."""
    tri, feed = geo.sheets(size)
    key = lambda q: tuple(np.round(q, 9))
    index = {}
    for q in tri.reshape(-1, 3):
        index.setdefault(key(q), len(index))
    T = np.array([[index[key(q)] for q in t] for t in tri])
    P = geo.to_space(np.array(list(index)))
    if curved:
        mid = np.stack([(tri[:, (l + 1) % 3] + tri[:, (l + 2) % 3])/2 for l in range(3)], 1)
        S = en.curved(P, T, p, mid=geo.to_space(mid))
    else:
        S = en.flat(P, T, p)
    on = {i for q, i in index.items() if abs(q[0] - feed[0, 0]) < 1e-9 and q[2] == 0
          and feed[0, 1] - 1e-9 < q[1] < feed[1, 1] + 1e-9}
    return S, np.ptp(tri[:, :, 2], axis=1) > 0, tri[:, :, 2].max(1) > 0, on


def feed(S, strip, on):
    """Gap vector v: <f_n, E_gap> = V v_n; current into the strip v . x (edge unknowns from ground to strip)."""
    v = np.zeros(S.N)
    for n, (a, b, tp, tm) in enumerate(S.edge):
        if a in on and b in on and strip[tp] != strip[tm]:
            v[n] = (-1.0 if strip[tp] else 1.0)*S.flux[n]
    return v


def directions(n=16):
    """Gauss in cos(theta) times uniform phi: rhat (2 n^2, 3), weights (sum 4 pi)."""
    x, w = np.polynomial.legendre.leggauss(n)
    ph = 2*np.pi*np.arange(2*n)/(2*n)
    st = np.sqrt(1 - x**2)
    rhat = np.stack([np.outer(st, np.cos(ph)), np.outer(st, np.sin(ph)), np.outer(x, np.ones(2*n))], -1)
    return rhat.reshape(-1, 3), np.outer(w, np.full(2*n, np.pi/n)).ravel()


def cut(phi, n=181):
    """Directions in the plane phi, theta from -180 to 180 deg."""
    th = np.radians(np.linspace(-180, 180, n))
    return np.degrees(th), np.stack([np.sin(th)*np.cos(phi), np.sin(th)*np.sin(phi), np.cos(th)], 1)


def run(size=0.06, p=1, curved=True, order=0, threads=0):
    """Input impedance (ohm), power check, gain cuts (dBi) and times."""
    t0 = time.time()
    S, strip, up, on = build(size, p, curved)
    m = mo.Model(K, [(1, 1)])
    m.add(S, mo.Face('PEC', 0, 0))
    v = feed(S, strip, on)
    t1 = time.time()
    Z = m.fill(order, threads)
    t2 = time.time()
    x = np.linalg.solve(Z, v/mo.ETA0)                    # 1 V: Z x = <f, E_gap>/eta0
    t3 = time.time()
    zin = 1/(v @ x)
    pin = 0.5*np.real(1/zin)
    rhat, w = directions()
    prad = w @ (np.abs(m.far(x, rhat, 0, order, threads))**2).sum(1)/(2*mo.ETA0)
    gain = {}
    for name, phi in (('xz', 0.0), ('yz', np.pi/2)):
        th, d = cut(phi)
        U = (np.abs(m.far(x, d, 0, order, threads))**2).sum(1)/(2*mo.ETA0)
        gain[name] = 10*np.log10(np.maximum(4*np.pi*U/pin, 1e-30))
    return dict(size=size, p=p, curved=curved, triangles=S.nt, N=S.N, junction_rows=len(S.extra[0]),
                zin=zin, power_ratio=float(prad/pin), theta=th, gain=gain, surface=S, raised=up,
                fill_s=t2 - t1, solve_s=t3 - t2, total_s=time.time() - t0)


def plot(fig, res):
    """Mesh of the last run (raised parts orange), gain cuts and, for several runs, gain change against the
    last run."""
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    r = res[-1]
    S = r['surface']
    V = S.x.reshape(S.nt, -1, 3)[:, :3]
    nc = 3 if len(res) > 1 else 2
    ax = fig.add_subplot(1, nc, 1, projection='3d')
    col = np.where(r['raised'][:, None], [[0.95, 0.6, 0.2, 1.0]],
                   [[0.6, 0.7, 0.9, 0.5]])
    ax.add_collection3d(Poly3DCollection(V, facecolors=col, edgecolors='k', linewidths=0.2))
    lo, hi = V.reshape(-1, 3).min(0), V.reshape(-1, 3).max(0)
    c, h = (lo + hi)/2, (hi - lo).max()/2
    ax.set(xlim=(c[0] - h, c[0] + h), ylim=(c[1] - h, c[1] + h), zlim=(c[2] - h, c[2] + h),
           title=f"mesh, size {r['size']:g} wavelength")
    ax.view_init(elev=40, azim=-70)
    ax.set_axis_off()
    g = fig.add_subplot(1, nc, 2)
    d = fig.add_subplot(1, nc, 3) if nc == 3 else None
    for i, q in enumerate(res):
        lab = f"{'curved' if q['curved'] else 'flat'} p{q['p']}: Zin {q['zin'].real:.2f}{q['zin'].imag:+.2f}j"
        for name, ls in (('xz', '-'), ('yz', '--')):
            g.plot(q['theta'], q['gain'][name], ls, color=f'C{i}', label=lab if ls == '-' else None)
            if q is not r:
                d.semilogy(q['theta'], np.abs(q['gain'][name] - r['gain'][name]) + 1e-6, ls, color=f'C{i}')
    g.set(xlabel='theta [deg]', ylabel='gain [dBi]', title='gain: cut xz (solid), yz (dashed)', ylim=(-30, None))
    g.grid(alpha=0.3)
    g.legend(fontsize=8)
    if d:
        d.set(xlabel='theta [deg]', ylabel='|gain change| [dB]', title='against the last run')
        d.grid(alpha=0.3)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--size', type=float, default=0.06, help='mesh size in wavelengths (default 0.06)')
    ap.add_argument('--p', default='1', help='basis degrees, comma list (default 1)')
    ap.add_argument('--geo', default='flat,curved', help='flat, curved or both (default)')
    ap.add_argument('--order', type=int, default=0, help='0 frozen orders, -1 fast preset')
    ap.add_argument('--threads', type=int, default=0, help='engine threads (0: all)')
    ap.add_argument('--png', help='write mesh and gain cuts to this file')
    ap.add_argument('--json', help='write results to this file')
    a = ap.parse_args(argv)
    res = [run(a.size, int(p), g == 'curved', a.order, a.threads)
           for g in a.geo.split(',') for p in a.p.split(',')]
    print('| geo | p | triangles | N | Zin [ohm] | P_rad/P_in | fill s | solve s |\n|---|---|---|---|---|---|---|---|')
    for r in res:
        print(f"| {'curved' if r['curved'] else 'flat'} | {r['p']} | {r['triangles']} | {r['N']} | "
              f"{r['zin'].real:.4f}{r['zin'].imag:+.4f}j | {r['power_ratio']:.6f} | {r['fill_s']:.2f} | "
              f"{r['solve_s']:.2f} |", flush=True)
    if a.json:
        keep = ('size', 'p', 'curved', 'triangles', 'N', 'power_ratio', 'fill_s', 'solve_s')
        with open(a.json, 'w') as f:
            json.dump([dict({k: r[k] for k in keep}, zin=[r['zin'].real, r['zin'].imag],
                            gain={c: g.tolist() for c, g in r['gain'].items()}) for r in res], f)
    if a.png:
        from matplotlib.figure import Figure
        fig = Figure(figsize=(14 if len(res) > 1 else 9.5, 4.2), layout='constrained')
        plot(fig, res)
        fig.savefig(a.png, dpi=110)
    return res


if __name__ == '__main__':
    main()
