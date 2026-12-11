"""Outer rule of a near pair: the planar rule of handbook Section 5.4 (pm_near_tri), on the chord triangles.

Rays run from the vertex a of T farthest from T'; v selects the ray, u runs along it.  Each level is cut
midway between its sinh centres and sinh-mapped about the nearest centre."""
import numpy as np

from quad import gauss01

ACTIVE, STEP, PANELS = 0.5, 2.3, 6


def pt_seg(x, a, b):
    """Closest point of segment (a, b) to x, and the distance."""
    e = b - a
    y = a + np.clip((x - a) @ e/(e @ e), 0, 1)*e
    return y, np.linalg.norm(x - y)


def pt_tri(x, T):
    """Closest point of triangle T (3, 3) to x, and the distance."""
    n = np.cross(T[1] - T[0], T[2] - T[0])
    y = x - (x - T[0]) @ n/(n @ n)*n
    if all(np.cross(T[(i + 1) % 3] - T[i], y - T[i]) @ n >= 0 for i in range(3)):
        return y, np.linalg.norm(x - y)
    return min((pt_seg(x, T[i], T[(i + 1) % 3]) for i in range(3)), key=lambda c: c[1])


def seg_seg(a, b, c, d):
    """Closest approach of segments (a, b) and (c, d): parameters s, t in [0, 1] and the distance."""
    e, f, r = b - a, d - c, a - c
    ee, ff, ef = e @ e, f @ f, e @ f
    den = ee*ff - ef*ef
    s = np.clip((ef*(f @ r) - ff*(e @ r))/den, 0, 1) if den > 1e-14*ee*ff else 0.0
    t = np.clip((ef*s + f @ r)/ff, 0, 1)
    s = np.clip((ef*t - e @ r)/ee, 0, 1)
    return s, t, np.linalg.norm(r + s*e - t*f)


def seg_tri(a, b, T):
    """Point of triangle T closest to segment (a, b), and the distance (end points and edges)."""
    best = min(pt_tri(a, T), pt_tri(b, T), key=lambda c: c[1])
    for i in range(3):
        s, t, d = seg_seg(a, b, T[i], T[(i + 1) % 3])
        if d < best[1]:
            best = (T[i] + t*(T[(i + 1) % 3] - T[i]), d)
    return best


def add_centre(level, cen, wid):
    """Keep the centre if its width is active and no kept centre lies within the larger width."""
    if not wid < ACTIVE:
        return
    for i, (c, w) in enumerate(level):
        if abs(cen - c) <= max(wid, w):
            if wid < w:
                level[i] = (cen, wid)
            return
    level.append((cen, wid))


def sinh_rule(n, extra, ak, lo, hi, cen, h):
    """Rule on [lo, hi], sinh-mapped about cen with width h (None: plain Gauss).  Panels of at most STEP
    in the sinh variable; a panel takes up to `extra` more points for the phase ak."""
    s, w = [], []
    if h is None:
        np_ = n + min(extra, max(0, int(np.ceil(0.4*ak*(hi - lo) - 1))))
        g, gw = gauss01(np_)
        return lo + (hi - lo)*g, (hi - lo)*gw
    h = min(max(h, 1e-15), hi - lo)
    so, si = np.arcsinh((lo - cen)/h), np.arcsinh((hi - cen)/h)
    panels = max(1, min(PANELS, int(np.ceil((si - so)/STEP - 1e-9))))
    for ip in range(panels):
        sa, sb = so + ip*(si - so)/panels, so + (ip + 1)*(si - so)/panels
        va, vb = cen + h*np.sinh(sa), cen + h*np.sinh(sb)
        g, gw = gauss01(n + min(extra, max(0, int(np.ceil(0.4*ak*(vb - va) - 1)))))
        sg = sa + (sb - sa)*g
        s.append(cen + h*np.sinh(sg))
        w.append((sb - sa)*h*np.cosh(sg)*gw)
    return np.concatenate(s), np.concatenate(w)


def line_rule(level, n, extra, ak):
    """Rule on [0, 1] for the centres of one level."""
    level = sorted(level)
    cuts = sorted([0.0, 1.0] + [m for m in ((a[0] + b[0])/2 for a, b in zip(level, level[1:])) if 0 < m < 1])
    s, w = [], []
    for lo, hi in zip(cuts, cuts[1:]):
        if hi - lo <= 1e-12:
            continue
        near = min(level, key=lambda c: max(lo - c[0], c[0] - hi, 0), default=(0, None))
        si, wi = sinh_rule(n, extra, ak, lo, hi, *near)
        s.append(si)
        w.append(wi)
    return np.concatenate(s), np.concatenate(w)


def collapsed(r, eb, ec, nt):
    lb, lc = np.cross(r, ec) @ nt, np.cross(eb, r) @ nt
    a2 = np.cross(eb, ec) @ nt
    u = (lb + lc)/a2
    return u, (lc/a2/u if u > 1e-300 else 0.0)


def outer_rule(T, S, n, k):
    """Points (N, 2) of the reference triangle of T and weights (sum 1/2) for a potential of S.
    T, S (3, 3): chord triangles."""
    ia = int(np.argmax([pt_tri(v, S)[1] for v in T]))
    ib, ic = (ia + 1) % 3, (ia + 2) % 3
    a0, eb, ec = T[ia], T[ib] - T[ia], T[ic] - T[ia]
    nt = np.cross(eb, ec)
    nt /= np.linalg.norm(nt)
    el = np.linalg.norm(ec - eb)
    ak = abs(k)
    extra = min(16, int(np.ceil(0.5*ak*max(np.linalg.norm(p - q) for p in T for q in S))))
    lv = []
    add_centre(lv, 0.0, pt_tri(T[ib], S)[1]/el)
    add_centre(lv, 1.0, pt_tri(T[ic], S)[1]/el)
    for l in range(3):
        p, q = S[l], S[(l + 1) % 3]
        for x, d in (seg_tri(p, q, T), pt_seg(a0, p, q)):
            u, v = collapsed(x - a0, eb, ec, nt)
            if u > 1e-6:
                add_centre(lv, v, d/(max(u, 0.1)*el))
        v, _, d = seg_seg(T[ib], T[ic], p, q)
        add_centre(lv, v, d/el)
        d = (p - a0) @ nt
        u, v = collapsed(p - d*nt - a0, eb, ec, nt)
        if 1e-6 < u < 1 and 0 < v < 1:
            add_centre(lv, v, abs(d)/(max(u, 0.1)*el))
    pts, wts = [], []
    for v, wv in zip(*line_rule(lv, n, extra, ak*el)):
        e = (1 - v)*eb + v*ec
        en = np.linalg.norm(e)
        lu = []
        x, d = seg_tri(a0, a0 + e, S)
        add_centre(lu, float(np.clip((x - a0) @ e/en**2, 0, 1)), d/en)
        for l in range(3):
            u, _, d = seg_seg(a0, a0 + e, S[l], S[(l + 1) % 3])
            add_centre(lu, u, d/en)
        u, wu = line_rule(lu, n, extra, ak*en)
        bary = np.zeros((len(u), 3))
        bary[:, ia], bary[:, ib], bary[:, ic] = 1 - u, u*(1 - v), u*v
        pts.append(bary[:, 1:])
        wts.append(u*wu*wv)
    return np.concatenate(pts), np.concatenate(wts)
