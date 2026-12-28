"""Independent reference for the PEAKMOM moments and the test data generator (numba).

No singularity subtraction, only coordinate maps. Inner potentials S_j(r), S'_j(r): signed edge decomposition of T'
about the projection of r, Duffy (u, tau) with sinh maps in tau and u, panelled Gauss-Legendre. Outer integrals:
vertex-Duffy tanh-sinh with every edge and close vertex pair on a parameter boundary.

    python reference.py   writes ../test/reference.txt and ../test/reference_point.txt
    python reference.py --selftest   closed-form self terms; exit 1 above 1e-12
"""
import math
import os
import sys

import numpy as np
from numba import njit, prange

PI4 = 4.0 * math.pi


def abc_table(p):
    """Lattice exponents (a, b, c) of the order-p nodes: vertices, edge nodes, interior."""
    M = (p + 1) * (p + 2) // 2
    abc = np.zeros((M, 3), np.int64)
    for j in range(3):
        abc[j, j] = p
    j = 3
    for e in range(3):
        a = (e + 1) % 3
        b = (a + 1) % 3
        for kk in range(1, p):
            abc[j, a] = p - kk
            abc[j, b] = kk
            j += 1
    for ia in range(1, p - 1):
        for ib in range(1, p - ia):
            abc[j] = (ia, ib, p - ia - ib)
            j += 1
    return abc


def gl01(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (x + 1.0), 0.5 * w


def tanh_sinh01(h, tmax=3.6, wmin=1e-22):
    """Tanh-sinh nodes on [0, 1]: x, 1 - x (both accurate), w."""
    ks = np.arange(-int(round(tmax / h)), int(round(tmax / h)) + 1)
    t = ks * h
    s = math.pi * np.sinh(t)
    x = 1.0 / (1.0 + np.exp(-s))
    cx = 1.0 / (1.0 + np.exp(s))
    w = h * math.pi * np.cosh(t) * x * cx
    keep = w > wmin
    return x[keep], cx[keep], w[keep]


@njit(cache=True)
def _rfun(p, m, xi):
    v = 1.0
    for kk in range(m):
        v *= (p * xi - kk)
    f = 1.0
    for kk in range(2, m + 1):
        f *= kk
    return v / f


@njit(cache=True)
def _shapes(p, abc, lam, E, u, out):
    """Order-p shapes at the barycentrics lam + u (E - lam)."""
    b0 = lam[0] + u * (E[0] - lam[0])
    b1 = lam[1] + u * (E[1] - lam[1])
    b2 = lam[2] + u * (E[2] - lam[2])
    for j in range(abc.shape[0]):
        out[j] = _rfun(p, abc[j, 0], b0) * _rfun(p, abc[j, 1], b1) * _rfun(p, abc[j, 2], b2)


@njit(cache=True)
def _seg_closest(r, a, b):
    """Parameter of the point of the segment a-b closest to r."""
    d = b - a
    dd = d[0] * d[0] + d[1] * d[1] + d[2] * d[2]
    t = ((r[0] - a[0]) * d[0] + (r[1] - a[1]) * d[1] + (r[2] - a[2]) * d[2]) / dd
    return min(max(t, 0.0), 1.0)


@njit(cache=True)
def _sinh_nodes(lo, hi, cen, h, PL, kl, xg, wg, s, ws):
    """Panelled Gauss rule on [lo, hi] sinh-mapped about cen with width h (at most the length), one panel
    per PL in the sinh variable and per phase 2 of kl (|k| times the length); returns the count."""
    h = min(h, hi - lo)
    slo = math.asinh((lo - cen) / h)
    shi = math.asinh((hi - cen) / h)
    npan = max(1, int(math.ceil((shi - slo) / PL)), int(math.ceil(kl / 2.0)))
    dl = (shi - slo) / npan
    n = 0
    for ip in range(npan):
        for ig in range(xg.shape[0]):
            sig = slo + dl * (ip + xg[ig])
            s[n] = cen + h * math.sinh(sig)
            ws[n] = dl * wg[ig] * h * math.cosh(sig)
            n += 1
    return n


@njit(cache=True)
def _inner_tensor(r, Q, nQ, A2, p, abc, k, want_c, xg, wg, PL, outS, outC):
    """S_j(r), S'_j(r) of Q for r whose projection lies well outside Q: Duffy about the sharpest vertex,
    x = v0 + s d(t), d(t) = (1 - t)(v1 - v0) + t(v2 - v0), sinh maps in t about the ray through the closest
    point of Q and in s about that point along every ray."""
    M = abc.shape[0]
    ng = xg.shape[0]
    ik = 1j * k
    lam = np.empty(3)
    E = np.zeros(3)
    Nb = np.empty(M)
    # Sharpest vertex v0 (largest cosine), its neighbours v1, v2 in the cyclic order.
    best = -2.0
    i0 = 0
    for i in range(3):
        a = Q[(i + 1) % 3] - Q[i]
        b = Q[(i + 2) % 3] - Q[i]
        c = (a[0] * b[0] + a[1] * b[1] + a[2] * b[2]) / math.sqrt((a @ a) * (b @ b))
        if c > best:
            best = c
            i0 = i
    i1 = (i0 + 1) % 3
    i2 = (i0 + 2) % 3
    v0 = Q[i0]
    e1 = Q[i1] - v0
    e2 = Q[i2] - v0
    # Closest point of Q to r (on an edge, r being outside): its barycentrics from the edge
    # parameter (a Gram solve would be as ill-conditioned as the triangle is thin), then
    # (s*, t*) and the distance.
    dmin = 1e300
    cs = 0.0
    ct = 0.5
    for e in range(3):
        ia = (e + 1) % 3
        ib = (e + 2) % 3
        t = _seg_closest(r, Q[ia], Q[ib])
        c = Q[ia] + t * (Q[ib] - Q[ia])
        d = math.sqrt((r - c) @ (r - c))
        if d < dmin:
            dmin = d
            lam[0] = 0.0
            lam[1] = 0.0
            lam[2] = 0.0
            lam[ia] = 1.0 - t
            lam[ib] = t
            cs = lam[i1] + lam[i2]
            ct = lam[i2] / cs if cs > 1e-12 else 0.5
    w0 = (r[0] - v0[0]) * nQ[0] + (r[1] - v0[1]) * nQ[1] + (r[2] - v0[2]) * nQ[2]
    e12 = math.sqrt((e2 - e1) @ (e2 - e1))
    ts = np.empty(128 * ng)
    wts = np.empty(128 * ng)
    ss = np.empty(64 * ng)
    wss = np.empty(64 * ng)
    # t pieces split where the far edge s = 1 passes closest to r (the near ridge of a thin Q
    # leaves through it), each about the nearer of that crossing and the closest point.
    ht = dmin / max(cs * e12, 1e-300)
    te = _seg_closest(r, Q[i1], Q[i2])
    pe = Q[i1] + te * (Q[i2] - Q[i1])
    he = math.sqrt((r - pe) @ (r - pe)) / e12
    nt = 0
    lo = 0.0
    for piece in range(2):
        hi = te if piece == 0 else 1.0
        if hi - lo > 1e-12:
            if ht + max(lo - ct, ct - hi, 0.0) <= he + max(lo - te, te - hi, 0.0):
                nt += _sinh_nodes(lo, hi, ct, ht, PL, 0.0, xg, wg, ts[nt:], wts[nt:])
            else:
                nt += _sinh_nodes(lo, hi, te, he, PL, 0.0, xg, wg, ts[nt:], wts[nt:])
        lo = hi
    for it in range(nt):
        t = ts[it]
        d = (1.0 - t) * e1 + t * e2
        dn = math.sqrt(d @ d)
        # closest s along this ray and the distance there
        sst = ((r - v0) @ d) / (dn * dn)
        pc = v0 + min(max(sst, 0.0), 1.0) * d
        drs = math.sqrt((r - pc) @ (r - pc))
        ns = _sinh_nodes(0.0, 1.0, sst, drs / dn, PL, abs(k) * dn, xg, wg, ss, wss)
        for i_s in range(ns):
            sv = ss[i_s]
            x = v0 + sv * d
            R = math.sqrt((r - x) @ (r - x))
            lam[i0] = 1.0 - sv
            lam[i1] = sv * (1.0 - t)
            lam[i2] = sv * t
            _shapes(p, abc, lam, E, 0.0, Nb)
            eikr = np.exp(ik * R)
            wt = A2 * sv * wts[it] * wss[i_s]
            vS = wt * eikr / (PI4 * R)
            for j in range(M):
                outS[j] += vS * Nb[j]
            if want_c:
                vC = -w0 * wt * (ik * R - 1.0) * eikr / (PI4 * R * R * R)
                for j in range(M):
                    outC[j] += vC * Nb[j]


@njit(cache=True)
def _inner(r, Q, nQ, A2, diam, p, abc, k, want_c, xg, wg, PL, outS, outC):
    """Adds S_j(r) and, if want_c, S'_j(r) of the triangle Q (unit normal nQ, twice the area A2) to outS, outC:
    the signed edge decomposition about the projection of r, or the tensor scheme when the projection lies
    more than a height and a half outside Q (the signed pieces would cancel by the aspect ratio)."""
    M = abc.shape[0]
    Nb = np.empty(M)
    E = np.empty(3)
    lam = np.empty(3)
    w0 = (r[0] - Q[0, 0]) * nQ[0] + (r[1] - Q[0, 1]) * nQ[1] + (r[2] - Q[0, 2]) * nQ[2]
    if abs(w0) <= 1e-14*diam:
        w0 = 0.0
    rho = np.array((r[0] - w0 * nQ[0], r[1] - w0 * nQ[1], r[2] - w0 * nQ[2]))
    for e in range(3):
        a = (e + 1) % 3
        b = (e + 2) % 3
        ex = Q[b] - Q[a]
        px = rho - Q[a]
        lam[e] = ((ex[1] * px[2] - ex[2] * px[1]) * nQ[0] + (ex[2] * px[0] - ex[0] * px[2]) * nQ[1]
                  + (ex[0] * px[1] - ex[1] * px[0]) * nQ[2]) / A2
    if min(lam[0], lam[1], lam[2]) < -1.5:
        _inner_tensor(r, Q, nQ, A2, p, abc, k, want_c, xg, wg, PL, outS, outC)
        return
    aw0 = abs(w0)
    sgw = 1.0 if w0 > 0.0 else -1.0
    ng = xg.shape[0]
    ik = 1j * k
    for e in range(3):
        a = (e + 1) % 3
        b = (e + 2) % 3
        ex = Q[b] - Q[a]
        ell2 = ex[0] * ex[0] + ex[1] * ex[1] + ex[2] * ex[2]
        ell = math.sqrt(ell2)
        h = abs(lam[e]) * A2 / ell
        if h <= 0.0:
            continue
        tau0 = ((rho[0] - Q[a, 0]) * ex[0] + (rho[1] - Q[a, 1]) * ex[1] + (rho[2] - Q[a, 2]) * ex[2]) / ell2
        H = math.sqrt(h * h + w0 * w0)
        slo = math.asinh(-tau0 * ell / H)
        shi = math.asinh((1.0 - tau0) * ell / H)
        npan = max(1, int(math.ceil((shi - slo) / PL)))
        dl = (shi - slo) / npan
        fac = lam[e] * A2
        E[e] = 0.0
        for ip in range(npan):
            for ig in range(ng):
                sig = slo + dl * (ip + xg[ig])
                wsig = dl * wg[ig]
                sh = math.sinh(sig)
                jt = (H / ell) * math.cosh(sig)
                tau = tau0 + (H / ell) * sh
                d = math.sqrt(h * h + H * H * sh * sh)
                E[a] = 1.0 - tau                    # edge point E(tau) from Q[a] to Q[b]
                E[b] = tau
                wt = fac * wsig * jt
                if w0 == 0.0:
                    nup = max(1, int(math.ceil(abs(k) * d / 2.0)))
                    for iup in range(nup):
                        for iu in range(ng):
                            u = (iup + xg[iu]) / nup
                            wu = wg[iu] / nup
                            _shapes(p, abc, lam, E, u, Nb)
                            val = wt * wu * np.exp(ik * u * d) / (PI4 * d)
                            for j in range(M):
                                outS[j] += val * Nb[j]
                else:
                    smax = math.asinh(d / aw0)
                    nsp = max(1, int(math.ceil(smax / PL)), int(math.ceil(abs(k) * d / 2.0)))
                    ds = smax / nsp
                    for isp in range(nsp):
                        for iu in range(ng):
                            s = ds * (isp + xg[iu])
                            ws = ds * wg[iu]
                            shs = math.sinh(s)
                            chs = math.cosh(s)
                            u = aw0 * shs / d
                            R = aw0 * chs
                            eikr = np.exp(ik * R)
                            _shapes(p, abc, lam, E, u, Nb)
                            vS = wt * ws * (aw0 / (d * d)) * shs * eikr / PI4
                            for j in range(M):
                                outS[j] += vS * Nb[j]
                            if want_c:
                                vC = -sgw * wt * ws * (shs / (chs * chs * d * d)) * (ik * R - 1.0) * eikr / PI4
                                for j in range(M):
                                    outC[j] += vC * Nb[j]


@njit(parallel=True, cache=True)
def _inner_batch(X, Q, nQ, A2, diam, p, abc, k, want_c, xg, wg, PL):
    S = np.zeros((X.shape[0], abc.shape[0]), np.complex128)
    C = np.zeros((X.shape[0], abc.shape[0]), np.complex128)
    for i in prange(X.shape[0]):
        _inner(X[i], Q, nQ, A2, diam, p, abc, k, want_c, xg, wg, PL, S[i], C[i])
    return S, C


def frame(P):
    """Unit normal, twice the area and diameter of the triangle P."""
    P = np.asarray(P, float)
    n = np.cross(P[1] - P[0], P[2] - P[0])
    A2 = np.linalg.norm(n)
    diam = max(np.linalg.norm(P[1] - P[0]), np.linalg.norm(P[2] - P[1]), np.linalg.norm(P[0] - P[2]))
    return n / A2, A2, diam


def shapes_np(p, bary):
    """bary: (n, 3) -> (n, M)."""
    abc = abc_table(p)
    out = np.ones((bary.shape[0], abc.shape[0]))
    for j in range(abc.shape[0]):
        for c in range(3):
            m = abc[j, c]
            v = np.ones(bary.shape[0])
            for kk in range(m):
                v *= (p * bary[:, c] - kk)
            out[:, j] *= v / math.factorial(m)
    return out


def _duffy_sub(P, bary_v, h_ts):
    """Vertex-Duffy tanh-sinh on the sub-triangle with T-barycentric vertices bary_v (apex first):
    r = v0 + u((1-t) v1 + t v2 - v0)."""
    x, cx, w = tanh_sinh01(h_ts)
    U, T = np.meshgrid(x, x, indexing='ij')
    CU, CT = np.meshgrid(cx, cx, indexing='ij')
    WU, WT = np.meshgrid(w, w, indexing='ij')
    U, T, CU, CT, WU, WT = (a.ravel() for a in (U, T, CU, CT, WU, WT))
    b0, b1, b2 = (np.asarray(b, float) for b in bary_v)
    bary = CU[:, None] * b0 + (U * CT)[:, None] * b1 + (U * T)[:, None] * b2
    V = np.array([b0 @ P, b1 @ P, b2 @ P])
    A2s = np.linalg.norm(np.cross(V[1] - V[0], V[2] - V[0]))
    return bary @ P, bary, A2s * U * WU * WT


def _split_tri(tri, pt, dr, n):
    """The barycentric triangle tri (3 x 3 rows) cut by the line through pt along dr in the plane of normal n;
    P-barycentrics stay affine, so the cut is done on the vertices' signed distances."""
    def sd(b):
        return np.cross(b @ _split_tri.P - pt, dr) @ n
    d = np.array([sd(b) for b in tri])
    eps = 1e-9 * np.abs(d).max()
    if (d >= -eps).all() or (d <= eps).all():
        return [tri]
    lone = int(np.argmax([(d[i] > eps) != (d[(i + 1) % 3] > eps) and (d[i] > eps) != (d[(i + 2) % 3] > eps)
                          for i in range(3)]))
    a, b = (lone + 1) % 3, (lone + 2) % 3
    xa = tri[lone] + d[lone] / (d[lone] - d[a]) * (tri[a] - tri[lone])
    xb = tri[lone] + d[lone] / (d[lone] - d[b]) * (tri[b] - tri[lone])
    return [np.array([tri[lone], xa, xb]), np.array([xa, tri[a], tri[b]]), np.array([xa, tri[b], xb])]


def outer_surface_nodes_split(P, h_ts, center=None, lines=()):
    """Outer rule on T: points, barycentrics, weights. lines: (point, direction) pairs in the plane of T along
    which T is cut first, so that a near ridge lies on a parameter boundary of the tanh-sinh maps; then
    center=None: two right sub-triangles split along the altitude from the largest angle (apexes at the acute
    vertices); else a fan about the barycentric point center."""
    P = np.asarray(P, float)
    E = np.eye(3)
    if lines:
        n = frame(P)[0]
        _split_tri.P = P
        tris = [E.copy()]
        for pt, dr in lines:
            tris = [piece for tri in tris for piece in _split_tri(tri, np.asarray(pt, float), np.asarray(dr, float), n)]
        parts = []
        for tri in tris:
            V = tri @ P
            ang = [math.acos(np.clip((V[(o + 1) % 3] - V[o]) @ (V[(o + 2) % 3] - V[o])
                                     / (np.linalg.norm(V[(o + 1) % 3] - V[o]) * np.linalg.norm(V[(o + 2) % 3] - V[o])
                                        + 1e-300), -1, 1)) for o in range(3)]
            o = int(np.argmax(ang))
            if np.linalg.norm(np.cross(V[1] - V[0], V[2] - V[0])) > 1e-14 * frame(P)[1]:
                parts.append(_duffy_sub(P, (tri[o], tri[(o + 1) % 3], tri[(o + 2) % 3]), h_ts))
    elif center is not None:
        c = np.asarray(center, float)
        parts = [_duffy_sub(P, (c, E[(e + 1) % 3], E[(e + 2) % 3]), h_ts) for e in range(3)]
    else:
        ang = []
        for o in range(3):
            a, b = P[(o + 1) % 3] - P[o], P[(o + 2) % 3] - P[o]
            ang.append(math.acos(np.clip(a @ b / (np.linalg.norm(a) * np.linalg.norm(b)), -1, 1)))
        o = int(np.argmax(ang))
        a, b = (o + 1) % 3, (o + 2) % 3
        s = (P[o] - P[a]) @ (P[b] - P[a]) / ((P[b] - P[a]) @ (P[b] - P[a]))
        m = (1 - s) * E[a] + s * E[b]
        parts = [_duffy_sub(P, (E[a], m, E[o]), h_ts), _duffy_sub(P, (E[b], E[o], m), h_ts)]
    return (np.vstack([q[0] for q in parts]), np.vstack([q[1] for q in parts]),
            np.concatenate([q[2] for q in parts]))


def outer_edge_nodes(P, e, h_ts, Pother=None):
    """Tanh-sinh along edge e of P, split at the projections of the vertices of Pother and at the closest
    approaches of its edges."""
    P = np.asarray(P, float)
    a, b = (e + 1) % 3, (e + 2) % 3
    ev = P[b] - P[a]
    ell = np.linalg.norm(ev)
    cuts = [0.0, 1.0]
    if Pother is not None:
        Q = np.asarray(Pother, float)
        for q in Q:
            t = (q - P[a]) @ ev / (ell * ell)
            if 1e-9 < t < 1 - 1e-9:
                cuts.append(float(t))
        for j in range(3):
            t = _seg_seg(P[a], P[b], Q[j], Q[(j + 1) % 3])[0]
            if 1e-9 < t < 1 - 1e-9:
                cuts.append(float(t))
    cuts = sorted(set(cuts))
    x, cx, w = tanh_sinh01(h_ts)
    Xs, Bs, Ws = [], [], []
    for t0, t1 in zip(cuts[:-1], cuts[1:]):
        L = t1 - t0
        bary = np.zeros((x.size, 3))
        bary[:, a] = (1.0 - t1) + L * cx        # 1 - t, accurate near t = 1
        bary[:, b] = t0 + L * x
        Xs.append(bary @ P)
        Bs.append(bary)
        Ws.append(ell * L * w)
    return np.vstack(Xs), np.vstack(Bs), np.concatenate(Ws)


def _seg_seg(a, b, c, d):
    """Closest points of the segments a-b and c-d: parameters (s, t)."""
    u, v, w = b - a, d - c, a - c
    uu, uv, vv, uw, vw = u @ u, u @ v, v @ v, u @ w, v @ w
    den = uu * vv - uv * uv
    s = np.clip((uv * vw - vv * uw) / den, 0, 1) if den > 1e-14 * uu * vv else 0.0
    t = np.clip((uv * s + vw) / vv, 0, 1)
    s = np.clip((uv * t - uw) / uu, 0, 1)
    return s, t


def _point_tri(x, P):
    """Barycentrics of the point of P closest to x."""
    n, A2, _ = frame(P)
    y = x - (x - P[0]) @ n * n
    lam = np.array([np.cross(P[(e + 1) % 3] - y, P[(e + 2) % 3] - y) @ n / A2 for e in range(3)])
    if lam.min() >= 0:
        return lam
    best = None
    for e in range(3):
        a, b = (e + 1) % 3, (e + 2) % 3
        t = np.clip((x - P[a]) @ (P[b] - P[a]) / ((P[b] - P[a]) @ (P[b] - P[a])), 0, 1)
        lam = np.zeros(3)
        lam[a], lam[b] = 1 - t, t
        d = np.linalg.norm(x - lam @ P)
        if best is None or d < best[0]:
            best = (d, lam)
    return best[1]


def tri_closest(P, Q):
    """Distance between the triangles and the barycentrics on P of a closest point."""
    best = None
    for i in range(3):
        for (X, Y, swap) in ((P, Q, False), (Q, P, True)):
            lam = _point_tri(X[i], Y)
            d = np.linalg.norm(X[i] - lam @ Y)
            if best is None or d < best[0]:
                best = (d, np.eye(3)[i] if not swap else lam)
    for i in range(3):
        for j in range(3):
            s, t = _seg_seg(P[i], P[(i + 1) % 3], Q[j], Q[(j + 1) % 3])
            d = np.linalg.norm(P[i] + s * (P[(i + 1) % 3] - P[i]) - Q[j] - t * (Q[(j + 1) % 3] - Q[j]))
            if d < best[0]:
                lam = np.zeros(3)
                lam[i], lam[(i + 1) % 3] = 1 - s, s
                best = (d, lam)
    return best


def ref_moments(Pt, Ps, k, p=1, parts='ABCD', h_ts=0.1, ng=16, PL=1.5, center=None):
    """The moments by the outer rules of this module over the inner potentials; the outer surface rule
    fans about the closest approach of T to T' when that lies inside T within half its diameter."""
    Pt, Ps = np.asarray(Pt, float), np.asarray(Ps, float)
    abc = abc_table(p)
    M = abc.shape[0]
    xg, wg = gl01(ng)
    k = complex(k)
    nS, A2S, dS = frame(Ps)
    nT, A2T, dT = frame(Pt)
    out = {}
    lines = []
    if center is None:
        d, lam = tri_closest(Pt, Ps)
        if 0 < d < 0.5 * dT:
            # The edges of T' within half a diameter of T, projected onto T: cuts of the outer rule.
            for j in range(3):
                a, b = Ps[j], Ps[(j + 1) % 3]
                dj = min(np.linalg.norm(a + s * (b - a) - (lam2 @ Pt)) for s, lam2 in
                         [(s, _point_tri(a + s * (b - a), Pt)) for s in np.linspace(0, 1, 41)])
                dr = (b - a) - ((b - a) @ nT) * nT
                if dj < 0.5 * dT and np.linalg.norm(dr) > 1e-9 * dS:
                    lines.append((a - ((a - Pt[0]) @ nT) * nT, dr / np.linalg.norm(dr)))
            if not lines and lam.min() > 1e-6:
                center = lam
    if 'A' in parts or 'C' in parts:
        X, B, W = outer_surface_nodes_split(Pt, h_ts, center, lines)
        S, C = _inner_batch(X, Ps, nS, A2S, dS, p, abc, k, 'C' in parts, xg, wg, PL)
        Nt = shapes_np(p, B)
        out['A'] = (Nt * W[:, None]).T @ S
        out['C'] = (Nt * W[:, None]).T @ C
    if 'B' in parts:
        Bm = np.zeros((M, M, 3), complex)
        for e in range(3):
            X, B, W = outer_edge_nodes(Pt, e, h_ts, Ps)
            S, _ = _inner_batch(X, Ps, nS, A2S, dS, p, abc, k, False, xg, wg, PL)
            Bm[:, :, e] = (shapes_np(p, B) * W[:, None]).T @ S
        out['B'] = Bm
    if 'D' in parts:
        Dm = np.zeros((M, M, 3), complex)
        for e in range(3):
            X, B, W = outer_edge_nodes(Ps, e, h_ts, Pt)
            S, _ = _inner_batch(X, Pt, nT, A2T, dT, p, abc, k, False, xg, wg, PL)
            Dm[:, :, e] = S.T @ (shapes_np(p, B) * W[:, None])
        out['D'] = Dm
    return out


def ref_point(Ps, k, pts, p=1, ng=16, PL=1.5):
    Ps = np.asarray(Ps, float)
    abc = abc_table(p)
    xg, wg = gl01(ng)
    nS, A2S, dS = frame(Ps)
    S, C = _inner_batch(np.asarray(pts, float), Ps, nS, A2S, dS, p, abc, complex(k), True, xg, wg, PL)
    return S, C


def arcioni_J(P):
    """Closed-form static p = 1 self terms: I1 = int int 1/R and J_ij = int int (r - p_i).(r' - p_j)/R."""
    P = np.asarray(P, float)
    ell = np.array([np.linalg.norm(P[2] - P[1]), np.linalg.norm(P[0] - P[2]), np.linalg.norm(P[1] - P[0])])
    A = 0.5 * np.linalg.norm(np.cross(P[1] - P[0], P[2] - P[0]))
    ph = 0.5 * ell.sum()
    lg = [math.log(1.0 - x / ph) for x in ell]
    I1 = -(4.0 / 3.0) * A * A * sum(g / x for g, x in zip(lg, ell))
    J = np.zeros((3, 3))
    for i in range(3):
        for j in range(3):
            m = i if i == j else 3 - i - j
            ib, ic = [q for q in range(3) if q != m]
            a, b, c = ell[m], ell[ib], ell[ic]
            La, Lb, Lc = lg[m], lg[ib], lg[ic]
            if i == j:
                J[i, i] = A * A / 30.0 * (
                    (10 + 3 * (c * c - a * a) / (b * b) - 3 * (a * a - b * b) / (c * c)) * a
                    - (5 - 3 * (a * a - b * b) / (c * c) - 2 * (b * b - c * c) / (a * a)) * b
                    - (5 + 3 * (c * c - a * a) / (b * b) + 2 * (b * b - c * c) / (a * a)) * c
                    + (a * a - 3 * b * b - 3 * c * c - 8 * A * A / (a * a)) * 2 / a * La
                    + (a * a - 2 * b * b - 4 * c * c + 6 * A * A / (b * b)) * 4 / b * Lb
                    + (a * a - 4 * b * b - 2 * c * c + 6 * A * A / (c * c)) * 4 / c * Lc)
            else:
                J[i, j] = A * A / 60.0 * (
                    (-10 + (c * c - a * a) / (b * b) - (a * a - b * b) / (c * c)) * a
                    + (5 + (a * a - b * b) / (c * c) - 6 * (b * b - c * c) / (a * a)) * b
                    + (5 - (c * c - a * a) / (b * b) + 6 * (b * b - c * c) / (a * a)) * c
                    + (2 * a * a - b * b - c * c + 4 * A * A / (a * a)) * 12 / a * La
                    + (9 * a * a - 3 * b * b - c * c + 4 * A * A / (b * b)) * 2 / b * Lb
                    + (9 * a * a - b * b - 3 * c * c + 4 * A * A / (c * c)) * 2 / c * Lc)
    return I1, J, ell, A


def rwg_from_A(P, Amat):
    """int int f_i.f_j/R from the static nodal A, its closed form, and int int 1/R from A and in closed form."""
    P = np.asarray(P, float)
    I1, J, ell, A = arcioni_J(P)
    F = (ell / (2 * A))[:, None, None] * (P[None, :, :] - P[:, None, :])   # F[i, a] = f_i(p_a)
    G = np.einsum('iax,jbx,ab->ij', F, F, PI4 * Amat)
    return G, np.outer(ell, ell) / (4 * A * A) * J, PI4 * Amat.sum(), I1


def rot(axis, ang):
    x, y, z = np.asarray(axis, float) / np.linalg.norm(axis)
    c, s = math.cos(ang), math.sin(ang)
    return np.array([[c + x * x * (1 - c), x * y * (1 - c) - z * s, x * z * (1 - c) + y * s],
                     [y * x * (1 - c) + z * s, c + y * y * (1 - c), y * z * (1 - c) - x * s],
                     [z * x * (1 - c) - y * s, z * y * (1 - c) + x * s, c + z * z * (1 - c)]])


def fold(Pt, ang):
    """Partner sharing edge (Pt[1], Pt[2]) with dihedral opening angle ang (pi = coplanar)."""
    a, b, c = Pt[1], Pt[2], Pt[0]
    axis = b - a
    m = a + ((c - a) @ axis)/(axis @ axis)*axis
    cm = m - (c - m)
    return np.array([b, a, m + rot(axis, math.pi - ang) @ (cm - m)])


def geometries():
    good = np.array([[0.1, -0.2, 0.3], [1.2, 0.1, 0.25], [0.35, 0.9, 0.6]])
    nG, _, dG = frame(good)
    G = {'self/good': (good, good, None),
         'self/obtuse150': (np.array([[0, 0, 0], [1, 0, 0], [0.9, 0.15, 0.0]]),)*2 + (None,),
         'self/cap1e-2': (np.array([[0, 0, 0], [1, 0, 0], [0.5, 1e-2, 0]]),)*2 + (None,),
         'self/dagger1e-2': (np.array([[0, 0, 0], [1, 0, 0], [1, 1e-2, 0]]),)*2 + (None,),
         'edge/coplanar': (good, fold(good, math.pi), None), 'edge/fold90': (good, fold(good, math.pi/2), None),
         'edge/fold20': (good, fold(good, math.pi/9), None), 'edge/fold170': (good, fold(good, math.pi*17/18), None)}
    v = good[1]
    G['vertex/coplanar'] = (good, np.array([v, v + (good[1] - good[0])*0.9 + 0.1*(good[2] - good[0]),
                                            v + (good[1] - good[2])*0.8]), None)
    G['vertex/tilted'] = (good, np.array([v, [2.0, 0.2, 0.9], [1.6, -0.7, 0.1]]), None)
    # Two slivers of a tip fan (the fine EMCC almond) sharing a vertex, their long edges 7 deg
    # apart and nearly coincident: the near ridge of the middle level crosses the far end.
    G['vertex/side-by-side'] = (np.array([[0.13837496696427407, 0.00579085096912687, 0.0],
                                          [0.14341349567015643, 0.0024151555279357012, 0.00026157720016403084],
                                          [0.14341349567015643, 0.002539444803284619, 0.0]]),
                                np.array([[0.13837496696427407, 0.005507426549082215, -0.0005964904537842794],
                                          [0.14341349567015643, 0.002539444803284619, 0.0],
                                          [0.14341349567015643, 0.0024151555279357012, -0.00026157720016403105]]), None)
    for dl in (1e-1, 1e-2, 1e-3):
        G[f'near/stacked{dl:.0e}'] = (good, good + dl*dG*nG, None)
    mirror = fold(good, math.pi)
    out = np.cross(good[2] - good[1], nG)
    out /= np.linalg.norm(out)
    if out @ (mirror[2] - good[1]) < 0:
        out = -out
    G['near/coplanar-gap5e-2'] = (good, mirror + 0.05*dG*out, None)
    hov = good.mean(axis=0) + 1e-2*dG*nG
    G['near/hover1e-2'] = (good, np.array([hov, hov + [0.6, 0.3, 0.7], hov + [-0.2, 0.7, 0.6]]), (1/3, 1/3, 1/3))
    G['far/3diam'] = (good, good + 3.0*dG*np.array([0.8, 0.5, 0.33]), None)
    return G


def lower(r3, p):
    """Moments of order p from order 3 by the nodal transfer T[j, a] = N_j^(p)(x_a^(3))."""
    T = shapes_np(p, abc_table(3)/3.0).T
    return dict(A=T @ r3['A'] @ T.T, C=T @ r3['C'] @ T.T, B=np.einsum('ia,abl,jb->ijl', T, r3['B'], T),
                D=np.einsum('ia,abl,jb->ijl', T, r3['D'], T))


def cz(v):
    return ' '.join(f'{x.real:.13e} {x.imag:.13e}' for x in np.ravel(v, order='F'))


def write_pairs(fn):
    G = geometries()
    full = {'self/good', 'edge/fold20', 'vertex/coplanar', 'near/stacked1e-02', 'far/3diam'}
    p3 = {'self/good', 'self/cap1e-2', 'edge/fold90', 'vertex/tilted', 'near/hover1e-2', 'far/3diam'}
    cases = [(name, k, 3 if name in p3 and k == 2 - 0.4j else 2)
             for name in G for k in (2 - 0.4j, 10.0, 0.0) if k == 2 - 0.4j or name in full]
    with open(fn, 'w', newline='\n') as f:
        f.write(f'{len(cases)}\n')
        for name, k, p in cases:
            Pt, Ps, center = G[name]
            near = name.startswith('near/')
            r = lower(ref_moments(Pt, Ps, k, p=3, parts='ABCD', h_ts=0.04 if near else 0.06, ng=24 if near else 20,
                                  center=center), p)
            f.write(f'{name} {p} {complex(k).real:.17g} {complex(k).imag:.17g}\n')
            f.write(' '.join(f'{v:.17g}' for v in Pt.ravel()) + '\n' + ' '.join(f'{v:.17g}' for v in Ps.ravel()) + '\n')
            f.write('\n'.join(cz(r[q]) for q in 'ABCD') + '\n')
            print(name, k, flush=True)


def write_points(fn):
    good = np.array([[0.1, -0.2, 0.3], [1.2, 0.1, 0.25], [0.35, 0.9, 0.6]])
    cap = np.array([[0, 0, 0], [1, 0, 0], [0.5, 1e-2, 0]])
    with open(fn, 'w', newline='\n') as f:
        f.write('4\n')
        for name, P in (('good', good), ('cap', cap)):
            n, _, d = frame(P)
            c = P.mean(0)
            e1 = (P[1] - P[0])/np.linalg.norm(P[1] - P[0])
            pts = np.array([c + h*d*n for h in (1e-1, 1e-4, 1e-8)] + [P[1] + 1e-3*d*n, 0.5*(P[1] + P[2]) + 1e-6*d*n,
                           c, 0.7*P[0] + 0.3*P[1], P[1] + 0.2*d*e1, c + 3*d*n + d*e1, P[0] - 0.05*d*e1 + 1e-3*d*n])
            for k in (2 - 0.4j, 10.0):
                S, C = ref_point(P, k, pts, p=2, ng=24, PL=1.2)
                f.write(f'{name} 2 {complex(k).real:.17g} {complex(k).imag:.17g} {len(pts)}\n')
                f.write(' '.join(f'{v:.17g}' for v in P.ravel()) + '\n')
                for i in range(len(pts)):
                    f.write(' '.join(f'{v:.17g}' for v in pts[i]) + '\n' + cz(S[i]) + '\n' + cz(C[i]) + '\n')


if __name__ == '__main__':
    if '--selftest' in sys.argv:
        for P in (np.array([[0, 0, 0], [1, 0, 0], [0.5, 3**0.5/2, 0]]),
                  np.array([[0, 0, 0], [1, 0, 0], [0.5, 1e-2, 0]])):
            Gm, J, I1, I1cf = rwg_from_A(P, ref_moments(P, P, 0.0, p=1, parts='A', h_ts=0.1, ng=16)['A'])
            e1, e2 = abs(I1 - I1cf)/abs(I1cf), np.abs(Gm - J).max()/np.abs(J).max()
            print(f'static self vs Arcioni: I1 {e1:.1e}, RWG {e2:.1e}')
            if not max(e1, e2) < 1e-12:
                sys.exit('selftest above 1e-12')
    else:
        here = os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir)
        write_points(os.path.join(here, 'reference_point.txt'))
        write_pairs(os.path.join(here, 'reference.txt'))
