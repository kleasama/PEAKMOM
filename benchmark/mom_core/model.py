"""Region model on the C engine: triangles point to faces; a face holds its boundary type, its two side
regions and its integral-equation control.  e^{-iwt}.

    m = Model(k0, media)                          media: (eps_r, mu_r) per region
    m.add(S, Face('D', plus=0, minus=1))          S: engine.flat or engine.curved surface; plus = normal side
    m.add(S2, Face('PEC', plus=1, form='CFIE', alpha=0.5))
    Z = m.fill(); b = m.rhs(sources); x = solve(Z, b); m.far(x, rhat); m.fields(x, pts, region)

Faces: 'D' (dielectric or magnetic interface): J and M shared by the sides, PMCHWT rows.  'PEC': J per side
that faces a region (one J if both sides face the same region: sheet, EFIE); rows EFIE, MFIE or CFIE.
'PMC': the dual, M per side; rows H-field IE, M-field IE or their mix.  Region -1: no field.
Unknowns J and m = M/ETA0.  Rows: E-type over ETA0, H-type as they are.
"""
import numpy as np

import engine as en

ETA0 = 376.730313668
L, NL, K, NK, IK, INK = range(6)


class Face:
    def __init__(self, kind, plus=0, minus=-1, form='EFIE', alpha=0.5):
        assert kind in ('D', 'PEC', 'PMC') and form in ('EFIE', 'MFIE', 'CFIE')
        assert kind != 'D' or min(plus, minus) >= 0, 'a dielectric face needs regions on both sides'
        self.kind, self.plus, self.minus, self.form, self.alpha = kind, plus, minus, form, alpha


class PlaneWave:
    """E = e exp(ik d.r) in region (default 0)."""

    def __init__(self, d, e, region=0):
        d = np.asarray(d, float)
        self.d, self.e, self.region = d/np.linalg.norm(d), np.asarray(e, complex), region

    def field(self, k, eta, r):
        ph = np.exp(1j*k*(np.atleast_2d(r) @ self.d))[:, None]
        return self.e*ph, np.cross(self.d, self.e)/eta*ph


class Dipole:
    """Electric (kind 'e', moment amp p, I l) or magnetic (kind 'm', K l) current element at r0 in region."""

    def __init__(self, r0, p, kind='e', amp=1.0, region=None):
        self.r0, self.p, self.kind, self.amp, self.region = (np.asarray(r0, float), np.asarray(p, complex), kind,
                                                             amp, region)

    def field(self, k, eta, r):
        """E, H (P, 3) of the element alone in medium (k, eta)."""
        d = np.atleast_2d(r) - self.r0
        R = np.linalg.norm(d, axis=1)[:, None]
        u = d/R
        g = np.exp(1j*k*R)/(4*np.pi*R)
        pu = u @ self.p

        def ee(et):
            return 1j*k*et*self.amp*g*((1 + 1j/(k*R) - 1/(k*R)**2)*self.p
                                       - (1 + 3j/(k*R) - 3/(k*R)**2)*pu[:, None]*u)
        he = self.amp*g*(1j*k - 1/R)*np.cross(u, self.p)
        return (ee(eta), he) if self.kind == 'e' else (-he, ee(1/eta))   # duality, eta -> 1/eta


class _Set:
    """One current set: kind 'J' or 'M' on face f; sides [(region, sigma, tau)]; unknowns off + 1 .. off + N."""

    def __init__(self, f, kind, sides, off, N):
        self.f, self.kind, self.sides, self.off, self.N = f, kind, sides, off, N


class Model:
    def __init__(self, k0, media):
        self.k0 = k0
        self.k, self.eta = [], []
        for eps, mu in media:
            m = np.sqrt(complex(eps)*complex(mu))
            self.k.append(k0*(m if m.imag >= 0 else -m))
            self.eta.append(ETA0*np.sqrt(complex(mu)/complex(eps)))
        self.parts = []

    def add(self, S, face):
        """Surface S (one engine surface) as face; its normal points to face.plus."""
        assert not self.parts or (S.curved, S.p) == (self.parts[0][0].curved, self.parts[0][0].p)
        self.parts.append((S, face))
        self._built = False

    def build(self):
        """All triangles in one surface; current sets, slots per region, coefficient tables."""
        S0 = self.parts[0][0]
        self.curved, self.p, self.nbf = S0.curved, S0.p, S0.nbf
        x = np.concatenate([S.x for S, _ in self.parts])
        tab = S0.tab if self.curved else np.concatenate([S.tab for S, _ in self.parts])
        self.t0 = np.cumsum([0] + [S.nt for S, _ in self.parts])
        nt = self.t0[-1]
        ident = np.arange(1, nt*self.nbf + 1, dtype=np.int32).reshape(nt, self.nbf)
        self.S = en.Surface(x, tab, ident, nt*self.nbf, self.p, self.curved, S0.fam)
        self.sets, off = [], 0
        for f, (S, face) in enumerate(self.parts):
            if face.kind == 'D':
                sides = [(face.plus, 1, 1), (face.minus, -1, -1)]
                kinds = [('J', sides), ('M', sides)]
            else:
                kd = 'J' if face.kind == 'PEC' else 'M'
                if face.plus == face.minus:
                    assert face.form == 'EFIE', 'a sheet (same region on both sides) takes EFIE only'
                    kinds = [(kd, [(face.plus, 1, 1)])]
                else:
                    kinds = [(kd, [(r, 1, tau)]) for r, tau in ((face.plus, 1), (face.minus, -1)) if r >= 0]
            for kd, sides in kinds:
                self.sets.append(_Set(f, kd, sides, off, S.N))
                off += S.N
        self.N, ncls, nreg = off, len(self.sets), len(self.k)
        self.slots = []
        for r in range(nreg):
            tri, cls, dof = [], [], []
            for c, st in enumerate(self.sets):
                if not any(rr == r for rr, _, _ in st.sides):
                    continue
                S = self.parts[st.f][0]
                xt, xd = S.extra
                d = np.concatenate([S.dof, xd]).astype(np.int64)
                tri.append(self.t0[st.f] + np.concatenate([np.arange(S.nt), xt]))
                cls.append(np.full(len(d), c))
                dof.append(np.where(d != 0, np.sign(d)*(np.abs(d) + st.off), 0))
            if tri:
                tri, cls, dof = np.concatenate(tri), np.concatenate(cls), np.concatenate(dof)
                o = np.argsort(tri, kind='stable')
                self.slots.append((tri[o], cls[o], dof[o]))
            else:
                self.slots.append((np.zeros(0, int), np.zeros(0, int), np.zeros((0, self.nbf), int)))
        self.coef = np.zeros((nreg, ncls, ncls, 6), complex)
        self.wrhs = np.zeros((nreg, ncls, 4), complex)          # weights of <t,E>/ETA0, <t,H>, <nxt,E>/ETA0, <nxt,H>
        for r in range(nreg):
            for a, A in enumerate(self.sets):
                sa = [(s, t) for rr, s, t in A.sides if rr == r]
                if not sa:
                    continue
                self.wrhs[r, a] = self._row(A, r, *sa[0])
                for b, B in enumerate(self.sets):
                    sb = [s for rr, s, _ in B.sides if rr == r]
                    if sb:
                        self.coef[r, a, b] = self._pair(A, B, r, sa[0][0]*sb[0], sa[0][1], a == b)
        self._built = True

    def _weights(self, A, r):
        """(w1, w2): weights of the field IE and of the n x field IE of a PEC or PMC row in region r."""
        face, rho = self.parts[A.f][1], self.eta[r]/ETA0
        rho = rho if face.kind == 'PEC' else 1/rho
        al = dict(EFIE=1.0, MFIE=0.0, CFIE=face.alpha)[face.form]
        return al, (1 - al)*rho

    def _row(self, A, r, sig, tau):
        face = self.parts[A.f][1]
        if face.kind == 'D':
            return [sig, 0, 0, 0] if A.kind == 'J' else [0, sig, 0, 0]
        w1, w2 = self._weights(A, r)
        return [w1, 0, 0, -tau*w2] if face.kind == 'PEC' else [0, w1, tau*w2, 0]

    def _pair(self, A, B, r, s, tau, same):
        """Coefficients (L, nL, K, nK, i4K, i4nK) of row set A against column set B in region r; s: sigma_A
        sigma_B; tau: side of A (+1 normal side)."""
        c = np.zeros(6, complex)
        e = self.eta[r]/ETA0
        kind = self.parts[A.f][1].kind
        if kind == 'D':
            w1, w2, E = 1.0, 0.0, A.kind == 'J'
        else:
            (w1, w2), E = self._weights(A, r), kind == 'PEC'
        if E:                                                  # E rows: eta L J + K M, over ETA0
            c[L] += w1*s*(e if B.kind == 'J' else 0)
            c[K] += w1*s*(0 if B.kind == 'J' else 1)
            c[NK] += w2*tau*s*(1 if B.kind == 'J' else 0)      # <n x t, H>: K J - L M/eta
            c[NL] += w2*tau*s*(0 if B.kind == 'J' else -1/e)
        else:                                                  # H rows: -K J + L M/eta
            c[K] += w1*s*(-1 if B.kind == 'J' else 0)
            c[L] += w1*s*(0 if B.kind == 'J' else 1/e)
            c[NL] += w2*tau*s*(e if B.kind == 'J' else 0)      # <n x t, E>: eta L J + K M
            c[NK] += w2*tau*s*(0 if B.kind == 'J' else 1)
        c[IK] = -0.5*tau*c[K]                                  # jump of K on the side of A
        c[INK] = -0.5*tau*c[NK] + (w2 if same else 0)          # and <t, J> (<t, M>) of the n x IE
        return c

    def fill(self, order=0, nthreads=0):
        """Z (N, N) complex, Fortran order; self.sec: pair and assembly seconds."""
        if not self._built:
            self.build()
        Z = np.zeros((self.N, self.N), complex, order='F')
        self.sec = en.fill(Z, self.S, self.k, self.slots, self.coef, order, nthreads)
        return Z

    def _sub(self, r):
        """Identity surface of the triangles of region r (one unknown per triangle function) and its rows."""
        tri = np.unique(self.slots[r][0])
        x = self.S.x[tri]
        tab = self.S.tab if self.curved else self.S.tab[tri]
        ident = np.arange(1, len(tri)*self.nbf + 1, dtype=np.int32).reshape(-1, self.nbf)
        return en.Surface(x, tab, ident, len(tri)*self.nbf, self.p, self.curved, self.S.fam), tri

    def _tested(self, r, src, order, nthreads):
        """<f, E>/ETA0, <f, H>, <n x f, E>/ETA0, <n x f, H> of source src in region r: (4, ntri, nbf)."""
        Sr, tri = self._sub(r)
        k, eta = self.k[r], self.eta[r]
        out = np.zeros((4, Sr.N), complex)
        for rot in (False, True):
            if isinstance(src, PlaneWave):
                P = en.pw(Sr, k, src.d, rot, order, nthreads)[:, :, 0]
                E, H = P @ src.e, P @ (np.cross(src.d, src.e)/eta)
            else:
                q = en.point(Sr, k, src.r0, order, nthreads, rot)
                A, Phi, G, C = (q[x][..., 0] for x in ('A', 'Phi', 'gradPhi', 'C'))
                Ef = 1j*k*eta*A + 1j*eta/k*G               # field of f as an electric current
                Hf = 1j*k/eta*A + 1j/(k*eta)*G             # field of f as a magnetic current, H part
                if src.kind == 'e':                        # reciprocity
                    E, H = src.amp*(Ef @ src.p), src.amp*(C @ src.p)
                else:
                    E, H = -src.amp*(C @ src.p), src.amp*(Hf @ src.p)
            out[2*rot], out[2*rot + 1] = E/ETA0, H
        return out.reshape(4, len(tri), self.nbf), tri

    def rhs(self, sources, order=0, nthreads=0):
        """Right-hand side (N,) of the sources (PlaneWave, Dipole with region set)."""
        if not self._built:
            self.build()
        b = np.zeros(self.N, complex)
        for src in sources:
            r = src.region
            V, tri = self._tested(r, src, order, nthreads)
            pos = {t: i for i, t in enumerate(tri)}
            stri, scls, sdof = self.slots[r]
            w = self.wrhs[r][scls]                                 # (nslot, 4)
            rows = np.einsum('sq,qsa->sa', w, V[:, [pos[t] for t in stri]])
            d, v = sdof.ravel(), rows.ravel()
            m = d != 0
            np.add.at(b, np.abs(d[m]) - 1, np.sign(d[m])*v[m])
        return b

    def currents(self, x, r):
        """J, M per triangle function (n,) of the currents that radiate in region r, on its identity surface."""
        Sr, tri = self._sub(r)
        pos = {t: i for i, t in enumerate(tri)}
        J, M = np.zeros(Sr.N, complex), np.zeros(Sr.N, complex)
        stri, scls, sdof = self.slots[r]
        for i, (t, c) in enumerate(zip(stri, scls)):
            st = self.sets[c]
            sig = [s for rr, s, _ in st.sides if rr == r][0]
            d = sdof[i]
            v = np.where(d != 0, np.sign(d)*x[np.abs(d) - 1], 0)*sig
            o = pos[t]*self.nbf
            if st.kind == 'J':
                J[o:o + self.nbf] += v
            else:
                M[o:o + self.nbf] += ETA0*v
        return Sr, J, M

    def far(self, x, rhat, r=0, order=0, nthreads=0):
        """Far field F (nd, 3) in region r of the surface currents: E = F e^{ik r}/r."""
        Sr, J, M = self.currents(x, r)
        return en.far_field(Sr, self.k[r], self.eta[r], J, M, rhat, order, nthreads)

    def fields(self, x, pts, r, sources=(), order=0, nthreads=0):
        """E, H (np, 3) in region r at points off the surfaces: currents plus the sources of region r."""
        Sr, J, M = self.currents(x, r)
        E, H = en.fields(Sr, self.k[r], self.eta[r], J, M, pts, order, nthreads)
        for s in sources:
            if s.region == r:
                e, h = s.field(self.k[r], self.eta[r], pts)
                E, H = E + e, H + h
        return E, H
