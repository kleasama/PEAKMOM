"""Static moments of a flat triangle in closed form (handbook sec:static, Jarvenpaa et al. 2006).

M^d_ab = int s1^a s2^b (w^2 + |s|^2)^(d/2) ds over the triangle P, d odd, origin at the projection of the
field point, height w >= 0.  Batch: P (B, 3, 2), w (B,).  No division by w^2: M^d_00 only for d >= -3.
The point can be in the plane of P (w = 0) if it is not on P, and on the line of an edge.
"""
import numpy as np

SERIES_U = 0.2                        # edge series, eq:cv-jdown second line if r^2 < SERIES_U R^2 at the near end
SERIES_TERMS = 24                                 # 0.2^24 < 1e-16


class StaticMoments:
    """Moments of N triangles P (N, 3, 2) in the plane; w (N,): height of the observer above the origin.
    edges: per edge the unit tangent t, normal m, distance p, ends sm, sp and radii Rm, Rp; omega: solid angle."""
    def __init__(self, P, w):
        self.w = w = np.maximum(w, 1e-150)                      # omega / w stays finite off the triangle
        self._J, self._M, self._beta = {}, {}, {}
        centre = P.mean(1)
        dot = lambda p, q: np.einsum('bi,bi->b', p, q)
        self.edges = []
        for l in range(3):
            a, b = P[:, l], P[:, (l + 1) % 3]
            t = (b - a)/np.linalg.norm(b - a, axis=1)[:, None]                 # unit tangent
            m = np.stack([t[:, 1], -t[:, 0]], 1)
            m = m*np.where(dot(m, centre - a) > 0, -1.0, 1.0)[:, None]         # outward normal
            p, sm, sp = dot(m, a), dot(t, a), dot(t, b)                        # distance, end points
            r2 = p*p + w*w
            self.edges.append(dict(t=t, m=m, p=p, sm=sm, sp=sp, r2=r2, Rm=np.sqrt(r2 + sm*sm), Rp=np.sqrt(r2 + sp*sp)))
        # solid angle, eq:omega, magnitude
        r = np.concatenate([P, -np.broadcast_to(w[:, None, None], (len(w), 3, 1))], 2)
        n = np.linalg.norm(r, axis=2)
        num = np.abs(dot(r[:, 0], np.cross(r[:, 1], r[:, 2])))
        den = n.prod(1) + dot(r[:, 0], r[:, 1])*n[:, 2] + dot(r[:, 0], r[:, 2])*n[:, 1] + dot(r[:, 1], r[:, 2])*n[:, 0]
        self.omega = 2*np.arctan2(num, den)

    def _bracket(self, e, f):
        return f(e['sp'], e['Rp']) - f(e['sm'], e['Rm'])

    def J(self, l, d, c):
        """Edge integral int s^c R^d ds on edge l, eq:j0, eq:j12, eq:cv-jdown."""
        key = (l, d, c)
        if key in self._J:
            return self._J[key]
        e = self.edges[l]
        sm, sp, r2, Rm, Rp = e['sm'], e['sp'], e['r2'], e['Rm'], e['Rp']
        if c == 0 and d == -1:                                  # logarithm, three forms without cancellation
            with np.errstate(all='ignore'):
                v = np.where(sp <= 0, np.log((Rm - sm)/(Rp - sp)),
                             np.where(sm < 0, np.log((sp + Rp)*(Rm - sm)/r2), np.log((sp + Rp)/(sm + Rm))))
        elif c == 0 and d > 0:                                  # up, eq:j0
            v = (self._bracket(e, lambda s, R: s*R**d) + d*r2*self.J(l, d - 2, 0))/(d + 1)
        elif c == 0:                                            # down, eq:cv-jdown
            with np.errstate(all='ignore'):
                v = ((d + 3)*self.J(l, d + 2, 0) - self._bracket(e, lambda s, R: s*R**(d + 2)))/((d + 2)*r2)
            # foot of the point off the edge and r small: the bracket cancels; series in r^2/R^2
            near, far = np.minimum(np.abs(sm), np.abs(sp)), np.maximum(np.abs(sm), np.abs(sp))
            small = (sm*sp > 0) & (r2 < SERIES_U*(r2 + near**2))
            if small.any():
                Rn, Rf = np.where(small, np.sqrt(r2 + near**2), 1.0), np.where(small, np.sqrt(r2 + far**2), 1.0)
                total, ck, n = 0.0, 1.0, -d - 1
                for k in range(SERIES_TERMS):
                    total = total + ck*(Rn**-(n + 2*k) - Rf**-(n + 2*k))/(n + 2*k)
                    ck = ck*r2*(2*k + 1)/(2*k + 2)
                v = np.where(small, total, v)
        elif c == 1:
            v = self._bracket(e, lambda s, R: R**(d + 2))/(d + 2)
        else:
            v = self.J(l, d + 2, c - 2) - r2*self.J(l, d, c - 2)
        self._J[key] = v
        return v

    def _edge_poly(self, l, a, b):
        """Coefficients in s of s1^a s2^b on edge l, s_i = p m_i + s t_i."""
        key = (l, a, b)
        if key not in self._beta:
            e = self.edges[l]
            out = [np.ones_like(e['p'])]
            for i, k in ((0, a), (1, b)):
                for _ in range(k):
                    new = [np.zeros_like(e['p']) for _ in range(len(out) + 1)]
                    for j, c in enumerate(out):
                        new[j] = new[j] + e['p']*e['m'][:, i]*c
                        new[j + 1] = new[j + 1] + e['t'][:, i]*c
                    out = new
            self._beta[key] = out
        return self._beta[key]

    def E(self, l, d, a, b):
        """Edge integral int s1^a s2^b R^d ds, eq:j12."""
        return sum(c*self.J(l, d, i) for i, c in enumerate(self._edge_poly(l, a, b)))

    def M(self, d, a, b):
        """Surface moment, eq:m00, eq:mab."""
        key = (d, a, b)
        if key in self._M:
            return self._M[key]
        w = self.w
        if a == 0 and b == 0:
            edge_sum = lambda d: sum(e['p']*self.J(l, d, 0) for l, e in enumerate(self.edges))
            if d == -3:
                v = self.omega/w
            elif d == -1:
                v = edge_sum(-1) - w*self.omega
            elif d > 0:
                v = (edge_sum(d) + d*w*w*self.M(d - 2, 0, 0))/(d + 2)
            else:
                raise ValueError('M^d_00 for d < -3 divides by w^2: not needed about the nearest point')
        elif a >= 1:
            v = sum(e['m'][:, 0]*self.E(l, d + 2, a - 1, b) for l, e in enumerate(self.edges))
            v = (v - ((a - 1)*self.M(d + 2, a - 2, b) if a >= 2 else 0))/(d + 2)
        else:
            v = sum(e['m'][:, 1]*self.E(l, d + 2, 0, b - 1) for l, e in enumerate(self.edges))
            v = (v - ((b - 1)*self.M(d + 2, 0, b - 2) if b >= 2 else 0))/(d + 2)
        self._M[key] = v
        return v
