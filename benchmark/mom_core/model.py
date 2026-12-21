"""Region model on the C engine: triangles point to faces; a face holds its type, its two side regions, its
integral equation (ie) and, for GIBC, its law.  e^{-iwt}.

    m = Model(k0, media)                          media: (eps_r, mu_r) per region
    m.add(S, Face('PEN', plus=0, minus=1))        S: engine.flat or engine.curved surface; plus = normal side
    m.add(S2, Face('PEC', plus=1, ie='CFIE', alpha=0.5))
    Z = m.fill(); b = m.rhs(src); x = engine.solve(Z, b); m.far(x, rhat, 0, sources=src); m.fields(x, pts, r, src)

Sources (one list for rhs, fields, far): incident PlaneWave, Dipole (element sets), Field; ports Gap (interface),
Feed (sheet) with I = m.current(x, port), Z_in = V/I; m.network(ports) gives Y (Z factored in place).

Types (one per face; faces of one interface may differ, _groups):
  'PEN'   penetrable interface of two regions: J and M shared by the sides; PMCHWT rows.
  'PEC'   J per side that faces a region (one J if both sides face one region: sheet, EFIE).
  'PMC'   the dual: M per side; rows H-field IE, M-field IE or their mix.
  'GIBC'  impedance law.  Opaque (Zs or Stack with a back): E_t = Zs n x H on each side in field.  Two-port
          (2 x 2 Z or Stack without back): E_t = Z11 J_a + Z12 J_b on side a (plus), Z21 J_a + Z22 J_b on side b.
          ie 'PS' (two-port wall, closed): J_a, M_a only; side b by the law (_f_ps).
PEC, PMC, GIBC: ie EFIE, MFIE or CFIE (alpha).  Placement by the regions: side (one region -1: no field), wall
(two regions), sheet (one region on both sides).  FORMS maps (type, law, placement, ie) to the builder of the
current sets; ROWS maps the row kind of a set to its coefficient rows.  A new formulation: one builder, one
FORMS entry (and one ROWS entry if its rows are new).
Unknowns J and m = M/ETA0.  Rows: E-type over ETA0, H-type as they are.
"""
import itertools

import numpy as np

import engine as en

ETA0 = 376.730313668
L, NL, K, NK, IK, INK = range(6)


def medium(k0, eps, mu, sigma=0.0):
    """k (Im >= 0), eta of relative eps, mu and conductivity sigma (S/m; lengths in m): eps + i sigma eta0/k0."""
    eps = complex(eps) + 1j*sigma*ETA0/k0
    m = np.sqrt(eps*complex(mu))
    return k0*(m if m.imag >= 0 else -m), ETA0*np.sqrt(complex(mu)/eps)


class Stack:
    """Thin layers (eps_r, mu_r, sigma S/m, t m), first on the plus side; normal incidence (local) ABCD.
    back: None (two-port, GIBC), 'PEC', or (sigma, mu_r) of a thick conductor (IBC).  No layers and a
    conductor back: Leontovich of the bare metal.  deembed: take the side-b medium out (abcd); None: model
    default (faces yes, interface metal no)."""

    def __init__(self, layers=(), back=None, deembed=None):
        self.layers, self.back, self.deembed = [tuple(L) for L in layers], back, deembed

    def abcd(self, k0, side_b=None):
        """ABCD from side b to side a.  side_b: (eps_r, mu_r) of side b; the sheet takes no room, so side-b
        medium over -T (T: stack thickness) is taken out (mesh on the side-a surface)."""
        A = np.eye(2, dtype=complex)
        lay = self.layers + ([(*side_b, 0.0, -sum(L[3] for L in self.layers))] if side_b is not None else [])
        for eps, mu, sig, t in lay:
            k, eta = medium(k0, eps, mu, sig)
            c, s = np.cos(k*t), np.sin(k*t)
            A = A @ np.array([[c, -1j*eta*s], [-1j*s/eta, c]])
        return A

    def zs(self, k0):
        """Input Zs (ohm) of the layers on the back."""
        (a, b), (c, d) = self.abcd(k0)
        if self.back == 'PEC':
            return b/d
        zb = medium(k0, 1, self.back[1], self.back[0])[1]
        return (a*zb + b)/(c*zb + d)

    def npol(self, k0, side_b=None):
        """Normal-polarisation weights (e, h), each (2, 2), Eq. (npol): delta E_a/ETA0 = grad (e[0] . d)/(i k0),
        delta E_b/ETA0 = -grad (e[1] . d)/(i k0), d = (div J_a, div J_b); delta H likewise with h and m =
        M/ETA0.  e = sum over the layers of int I_x I_y dz/eps: I_a, I_b are the line currents n x H(z) of unit
        J_a, J_b (D_n = div I/(i w); a series source at z reaches side s with the weight I_s: reciprocal); h: the
        dual (line voltage of unit m_a, m_b, mu).  Thin film: I linear.  side_b as in abcd: D_n, B_n of side b
        over -T, on side b only (T/eps_b, T/mu_b).  Conductor back: e[0, 0] = sum t/eps, rest 0 (D_n constant,
        B_n ~ 0); bare metal: 0."""
        out = np.zeros((2, 2, 2), complex)
        if self.back is not None:
            out[0, 0, 0] = sum(t/(eps + 1j*sig*ETA0/k0) for eps, _, sig, t in self.layers)
            return out
        lay = self.layers[::-1]                                            # from side b to side a
        k, eta = np.array([medium(k0, eps, mu, sig) for eps, mu, sig, _ in lay]).T
        t, n = np.array([L[3] for L in lay], float), len(lay)
        ph = np.exp(1j*k*t)
        for o, y, x, xb in ((out[0], eta, k/k0*ETA0/eta, side_b and side_b[0]),
                            (out[1], 1/eta, k/k0*eta/ETA0, side_b and side_b[1])):
            A, b = np.zeros((2*n, 2*n), complex), np.zeros((2*n, 2), complex)   # I = F e^{ikz} + G e^{ik(t - z)}
            A[0, :2], A[-1, -2:], b[0, 1], b[-1, 0] = (1, ph[0]), (ph[-1], 1), -1, 1   # I = -J_b at b, J_a at a
            for l in range(n - 1):                                         # I and y (G - F) continuous
                A[2*l + 1, 2*l:2*l + 4] = ph[l], 1, -1, -ph[l + 1]
                A[2*l + 2, 2*l:2*l + 4] = -y[l]*ph[l], y[l], y[l + 1], -y[l + 1]*ph[l + 1]
            F, G = np.linalg.solve(A, b).reshape(n, 2, 2).transpose(1, 0, 2)    # (n, 2): unit J_a, unit J_b
            q = np.expm1(2j*k*t)/(2j*k)
            S = np.einsum('l,lxy->xy', 1/x, (F[:, :, None]*F[:, None] + G[:, :, None]*G[:, None])*q[:, None, None]
                          + (F[:, :, None]*G[:, None] + G[:, :, None]*F[:, None])*(t*ph)[:, None, None])
            o[:] = [[S[0, 0], S[0, 1]], [-S[0, 1], (t.sum()/xb if xb else 0.0) - S[1, 1]]]
        return out

    def z(self, k0, side_b=None):
        """2 x 2 Z (ohm): E_t of side a, b from the outward currents J_a, J_b; side_b as in abcd.  det ABCD = 1 per
        layer (exact; a d - b c cancels for thick conductors)."""
        (a, b), (c, d) = self.abcd(k0, side_b)
        return np.array([[a, 1], [1, d]])/c


IES = {'PEN': ('PMCHWT', 'PS', 'CPS'), 'PEC': ('EFIE', 'MFIE', 'CFIE'), 'PMC': ('EFIE', 'MFIE', 'CFIE'),
       'GIBC': ('EFIE', 'MFIE', 'CFIE', 'PS')}     # integral equations per face type; first: default


class Face:
    """Face type, side regions (normal to plus; -1: no field), integral equation ie (None: first of IES),
    CFIE weight alpha, GIBC law: Zs (ohm, opaque), 2 x 2 Z (ohm, two-port) or Stack."""

    def __init__(self, type, plus=0, minus=-1, ie=None, alpha=0.5, law=None):
        ie = ie or IES[type][0]
        if ie not in IES[type]:
            raise ValueError('%s takes %s' % (type, ', '.join(IES[type])))
        if (law is not None) != (type == 'GIBC'):
            raise ValueError('law for GIBC only')
        self.type, self.plus, self.minus, self.ie, self.alpha, self.law = type, plus, minus, ie, alpha, law
        self.place = 'sheet' if plus == minus else 'side' if min(plus, minus) < 0 else 'wall'
        self.lawkind = None
        if type == 'GIBC':
            opaque = law.back is not None if isinstance(law, Stack) else np.ndim(law) == 0
            self.lawkind = 'opaque' if opaque else 'twoport'
        if max(plus, minus) < 0:
            raise ValueError('a face needs a region')
        if type == 'PEN' and self.place != 'wall':
            raise ValueError('PEN: interface of two regions')
        if self.lawkind == 'twoport' and self.place == 'side':
            raise ValueError('a two-port law needs regions on both sides')

    @property
    def opaque(self):
        return self.lawkind == 'opaque'

    @property
    def form(self):
        """Builder of the current sets (FORMS)."""
        key = (self.type, self.lawkind, self.place, self.ie)
        if key not in FORMS:
            raise ValueError('no formulation for (type, law, placement, ie) = %s' % (key,))
        return FORMS[key]


FORMS = {}            # (type, law kind, placement, ie) -> Model method (S, face, t0): current sets of one face


def _form(types, laws, places, ies):
    """Register a builder for the product of the keys."""
    def reg(fn):
        FORMS.update({k: fn for k in itertools.product(types, laws, places, ies)})
        return fn
    return reg


def frame(theta, phi, pol):
    """Direction d and polarisation e (angle pol from theta-hat) of a plane wave; angles in deg."""
    t, f, a = np.radians([theta, phi, pol])
    d = np.array([np.sin(t)*np.cos(f), np.sin(t)*np.sin(f), np.cos(t)])
    th = np.array([np.cos(t)*np.cos(f), np.cos(t)*np.sin(f), -np.sin(t)])
    ph = np.array([-np.sin(f), np.cos(f), 0.0])
    return d, np.cos(a)*th + np.sin(a)*ph


class Source:
    """Excitation protocol.  Model.rhs, far, fields and network take one list of sources and call:
    _add_rhs(m, b, order, nthreads) (b += rows of the source), _add_fields(m, r, pts, E, H) (field of the source
    in region r, for the total field) and _add_far(m, r, rhat, F) (far field of its known currents)."""

    def _add_rhs(self, m, b, order, nthreads):
        raise NotImplementedError

    def _add_fields(self, m, r, pts, E, H):
        return E, H

    def _add_far(self, m, r, rhat, F):
        return F


class Incident(Source):
    """Known field in one region (region None: Model.region of its points).  Subclasses give field(k, eta, pts)
    and _tested(m, r, order, nthreads): <f, E>/ETA0, <f, H>, <n x f, E>/ETA0, <n x f, H> (4, ntri, nbf), tri.
    Not in Model.far: far is the field of the surface currents."""
    region = None

    def _points(self):
        return np.zeros((0, 3))

    def _add_rhs(self, m, b, order, nthreads):
        m._incident(b, self, order, nthreads)

    def _add_fields(self, m, r, pts, E, H):
        if m._where(self) == r:
            e, h = self.field(m.k[r], m.eta[r], pts)
            E, H = E + e, H + h
        return E, H


class PlaneWave(Incident):
    """E = e exp(ik d.r) in region (default 0)."""

    def __init__(self, d, e, region=0):
        d = np.asarray(d, float)
        self.d, self.e, self.region = d/np.linalg.norm(d), np.asarray(e, complex), region

    def field(self, k, eta, r):
        ph = np.exp(1j*k*(np.atleast_2d(r) @ self.d))[:, None]
        return self.e*ph, np.cross(self.d, self.e)/eta*ph

    def _tested(self, m, r, order, nthreads):
        Sr, tri = m._sub(r)
        out = np.zeros((4, Sr.N), complex)
        for rot in (False, True):
            P = en.pw(Sr, m.k[r], self.d, rot, order, nthreads)[:, :, 0]
            out[2*rot], out[2*rot + 1] = P @ self.e/ETA0, P @ (np.cross(self.d, self.e)/m.eta[r])
        return out.reshape(4, len(tri), m.nbf), tri


class Dipole(Incident):
    """Electric (kind 'e': moment p in A m, I l) or magnetic ('m': K l, V m) current elements at points r0, times
    amp.  r0, p: (3,) one dipole, or (n, 3) a set of elements (impressed current J dV, J dS or I dl sampled by a
    quadrature of the caller; points off the surfaces).  region None: Model.region of the points."""

    def __init__(self, r0, p, kind='e', amp=1.0, region=None):
        if kind not in ('e', 'm'):
            raise ValueError("Dipole kind 'e' or 'm'")
        self.r0, self.p, self.kind, self.amp, self.region = (np.asarray(r0, float), np.asarray(p, complex), kind,
                                                             amp, region)
        if self.r0.shape[-1] != 3 or self.r0.shape != self.p.shape or self.r0.ndim > 2:
            raise ValueError('Dipole r0, p: (3,) or (n, 3)')

    def _points(self):
        return np.atleast_2d(self.r0)

    def field(self, k, eta, r):
        """E, H (P, 3) of the elements alone in medium (k, eta)."""
        E = H = None
        for r0, p in zip(np.atleast_2d(self.r0), np.atleast_2d(self.p)):
            e, h = self._one(k, eta, r, r0, p)
            E, H = (e, h) if E is None else (E + e, H + h)
        return E, H

    def _one(self, k, eta, r, r0, p):
        d = np.atleast_2d(r) - r0
        R = np.linalg.norm(d, axis=1)[:, None]
        u = d/R
        g = np.exp(1j*k*R)/(4*np.pi*R)
        pu = u @ p

        def ee(et):
            return 1j*k*et*self.amp*g*((1 + 1j/(k*R) - 1/(k*R)**2)*p - (1 + 3j/(k*R) - 3/(k*R)**2)*pu[:, None]*u)
        he = self.amp*g*(1j*k - 1/R)*np.cross(u, p)
        return (ee(eta), he) if self.kind == 'e' else (-he, ee(1/eta))   # duality, eta -> 1/eta

    def _tested(self, m, r, order, nthreads):
        """Reciprocity: the field of each function f at the points (point entry), points in chunks of STRIPE."""
        Sr, tri = m._sub(r)
        k, eta = m.k[r], m.eta[r]
        pts, mom = np.atleast_2d(self.r0), np.atleast_2d(self.p)
        nc = max(1, STRIPE//(160*Sr.N))             # 10 complex values per function and point
        out = np.zeros((4, Sr.N), complex)
        for rot in (False, True):
            E = H = None
            for c0 in range(0, len(pts), nc):
                q = en.point(Sr, k, pts[c0:c0 + nc], order, nthreads, rot)
                for j in range(len(pts[c0:c0 + nc])):
                    A, G, C = (q[x][..., j] for x in ('A', 'gradPhi', 'C'))
                    if rot:                                # n x f is not div-conforming: its edge charge
                        G = G + m._edge_grad(tri, k, pts[c0 + j])
                    Ef = 1j*k*eta*A + 1j*eta/k*G           # field of f as an electric current
                    Hf = 1j*k/eta*A + 1j/(k*eta)*G         # field of f as a magnetic current, H part
                    p = mom[c0 + j]
                    if self.kind == 'e':                   # reciprocity
                        e, h = self.amp*(Ef @ p), self.amp*(C @ p)
                    else:
                        e, h = -self.amp*(C @ p), self.amp*(Hf @ p)
                    E, H = (e, h) if E is None else (E + e, H + h)
            out[2*rot], out[2*rot + 1] = E/ETA0, H
        return out.reshape(4, len(tri), m.nbf), tri


class Field(Incident):
    """Impressed field E, H = fn(pts) (P, 3) in region (e.g. a beam or the field of a source not in this
    module); tested by Gauss-Legendre on the collapsed square, n points per axis (default p + 8).  The field
    must be smooth on the triangles of the region (its sources away from them)."""

    def __init__(self, fn, region=0, n=None):
        self.fn, self.region, self.n = fn, region, n

    def field(self, k, eta, r):
        return self.fn(np.atleast_2d(r))

    def _tested(self, m, r, order, nthreads):
        return m._tested_field(r, self.fn, self.n or m.p + 8)


class Port(Source):
    """Delta-gap port: voltage V; current I = c . x (Model.current), input impedance V/I, Model.network."""
    V = 1.0

    def _c(self, m, r=None):
        raise NotImplementedError


class Gap(Port):
    """Delta-gap port on an interface (Model.add with labels): tangential E = V delta_c nu on the PEC faces at
    the cut c, a chain of mesh edges from vertex a to vertex b: the vertices on the straight line a b, or the
    vertices where on(P) is true (curved cut).  Flat or curved triangles, any p.  It enters as the known
    magnetic line current M = -n x E = V' t delta_c (t: unit tangent of the cut) with end charges
    V' (delta_a - delta_b), sides as a mean M; ng Gauss points per cut edge.  Its line current radiates in
    Model.far and Model.fields."""

    def __init__(self, a, b, nu, V=1.0, ng=12, on=None):
        self.a, self.b, self.nu, self.V, self.ng, self.on = (np.asarray(a, float), np.asarray(b, float),
                                                             np.asarray(nu, float), V, ng, on)

    def _add_rhs(self, m, b, order, nthreads):
        b += m._gap_rhs(self, order, nthreads)

    def _c(self, m, r=None):
        return -m._cut(self, r)

    def _add_far(self, m, r, rhat, F):
        m._bind(self)
        k = m.k[r]
        for rr, sg, _ in self.sides:
            if rr == r:
                Lm = sg*np.exp(-1j*k*rhat @ self.x.T) @ (self.w[:, None]*self.Mt)
                F = F - 1j*k/(4*np.pi)*np.cross(rhat, Lm)
        return F

    def _add_fields(self, m, r, pts, E, H):
        m._bind(self)
        k, eta = m.k[r], m.eta[r]
        for rr, sg, _ in self.sides:
            if rr == r:
                d, G, dG = _green(pts, self.x, k)
                de, _, dGe = _green(pts, np.stack([self.a, self.b]), k)
                q = sg*self.Vp*np.array([1, -1])                                    # end charges
                E = E - sg*np.einsum('pq,q,pqc->pc', dG, self.w, np.cross(d, self.Mt[None]))
                H = H + 1j*k/eta*sg*G @ (self.w[:, None]*self.Mt) + 1j/(k*eta)*np.einsum('pq,q,pqc->pc', dGe, q, de)
        return E, H


class Feed(Port):
    """Delta-gap port on a sheet (no interface): rows <f_n, E> = V v_n.  v_n = +-flux of the edge unknown n on the
    cut that joins a triangle of a to one of b (+: from a to b); I = v . x.  The cut: the edges whose two
    vertices are on (vertex mask of each part, or a function of its points P).  a, b: triangle masks over the
    model triangles (parts in order), or functions of the triangle centroids (nt, 3)."""

    def __init__(self, on, a, b, V=1.0):
        self.on, self.a, self.b, self.V = on, a, b, V

    def _v(self, m):
        if getattr(self, 'model', None) is not m:
            if not m._built:
                m.build()
            cen = m.S.x[:, :9].reshape(-1, 3, 3).mean(1)
            A, B = (np.asarray(s(cen) if callable(s) else s, bool) for s in (self.a, self.b))
            on = [np.asarray(self.on(S.P) if callable(self.on) else self.on, bool) for S, _, _ in m.parts]
            v = np.zeros(m.N)
            for st in m.sets:
                if st.kind == 'J' and len(st.edge):            # J only (impedance faces carry RT M too)
                    u, w, tp, tm = st.edge.T
                    o = on[np.searchsorted(m.t0, tp[0], 'right') - 1]
                    hit = np.flatnonzero(o[u] & o[w] & ((A[tp] & B[tm]) | (B[tp] & A[tm])))
                    v[st.off + hit] = np.where(A[tp[hit]], 1.0, -1.0)*st.flux[hit]
            if not v.any():
                raise ValueError('feed: no edge unknown joins a to b on the cut')
            self.vec, self.model = v, m
        return self.vec

    def _add_rhs(self, m, b, order, nthreads):
        b += self.V*self._v(m)/ETA0

    def _c(self, m, r=None):
        return self._v(m)


def _nullspace(rows, n):
    """+-1 basis of the null space of the integer matrix rows (m, n), by exact rational elimination."""
    from fractions import Fraction
    A = [[Fraction(v) for v in r] for r in rows if any(r)]
    piv, i = [], 0
    for j in range(n):
        k = next((k for k in range(i, len(A)) if A[k][j] != 0), None)
        if k is None:
            continue
        A[i], A[k] = A[k], A[i]
        A[i] = [v/A[i][j] for v in A[i]]
        for k in range(len(A)):
            if k != i and A[k][j] != 0:
                A[k] = [x - A[k][j]*y for x, y in zip(A[k], A[i])]
        piv.append(j)
        i += 1
    out = []
    for f in (j for j in range(n) if j not in piv):
        v = [Fraction(0)]*n
        v[f] = Fraction(1)
        for r, j in enumerate(piv):
            v[j] = -A[r][f]
        assert all(x.denominator == 1 and abs(x) <= 1 for x in v), 'junction basis not +-1'
        out.append([int(x) for x in v])
    return out


def _merge(P, tol):
    """Vertex ids (n,): points within tol share one id."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    from scipy.spatial import cKDTree
    ij = cKDTree(P).query_pairs(tol, output_type='ndarray')
    return connected_components(coo_matrix((np.ones(len(ij)), ij.T), (len(P), len(P))), directed=False)[1]


STRIPE = 64 << 20     # bytes of a row stripe of the second matrix in fill (peak memory beside Z)
CSHEET = 1.0          # selection: mean + sheet form if c >= CSHEET (Eq. pairs), else the shielding form


def _dense(M):
    return M.toarray() if hasattr(M, 'toarray') else M


def _span(i):
    """Slice of the sorted indices i if they are consecutive (a view of Z, no gather), else i."""
    return slice(int(i[0]), int(i[-1]) + 1) if len(i) and i[-1] - i[0] == len(i) - 1 else i


def _add(Z, r, c, M):
    """Z[rows r, columns c] += M; r, c sorted indices (slices where consecutive)."""
    r, c = _span(r), _span(c)
    if isinstance(r, slice) or isinstance(c, slice):
        Z[r, c] += M
    else:
        Z[np.ix_(r, c)] += M


def _mkey(F):
    """Metal key of a face: (type, law) for PEC, GIBC; None for PEN, PMC."""
    if F.type not in ('PEC', 'GIBC'):
        return None
    z = F.law
    return F.type, repr((z.layers, z.back, z.deembed) if isinstance(z, Stack) else
                        (None if z is None else np.asarray(z).tolist()))


def _groups(faces, label):
    """Labels per interface call: one face type per triangle, several metal types per interface.  The first
    call takes the PEN and PMC triangles and the first metal key, each further call one more metal key; the
    other triangles get -1 (none).  The edges between the calls are junctions (_junctions)."""
    keys = list(dict.fromkeys(k for k in map(_mkey, faces) if k is not None)) or [None]
    for g, key in enumerate(keys):
        take = [(_mkey(F) == key) if _mkey(F) is not None else g == 0 for F in faces]
        yield np.where(np.asarray(take)[label], label, -1)


def _sheetform(Z):
    """True if a GIBC film (Z/ETA0) takes the mean + sheet form (Eq. msheet): c = max(|z_e|, |z_o|) >= CSHEET,
    z_e = (Z11 + Z12 + Z21 + Z22)/4 (mean E per J_s), z_o = Z11 + Z22 - Z12 - Z21 (E jump per mean J).  Small c
    (metal, thin shields): the shielding form, side M by the local map (Eq. ifimp); Z -> 0 is the PEC face (a check only)."""
    ze, zo = Z.sum()/4, Z[0, 0] + Z[1, 1] - Z[0, 1] - Z[1, 0]
    return max(abs(ze), abs(zo)) >= CSHEET


def _closed(T):
    """True if each edge of the triangles T (corner ids) has two of them: no rim."""
    e = np.sort(T[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), 1)
    return bool((np.unique(e, axis=0, return_counts=True)[1] == 2).all())


def _gstc(z):
    """Open GIBC sheet rows (z = Z/ETA0, symmetric): (two currents?, (w, cs, cx) of the J row, of the M row),
    Eq. (gstc), each over its largest coefficient.  z = c ones (resistive sheet): one J, E_a = c J."""
    n = np.abs(z).max() or 1.0
    d = (z[0, 0] - 2*z[0, 1] + z[1, 1])/n
    jr = (d, (z[0, 0]*z[1, 1] - z[0, 1]**2)/n, (z[0, 0] - z[0, 1])/n)
    if max(map(abs, jr)) <= 1e-12:
        return False, (1.0, z[0, 1], 0.0), None
    s = max(map(abs, jr))
    mr = (d, 1/n, (z[0, 1] - z[1, 1])/n)
    t = max(map(abs, mr))
    return True, tuple(v/s for v in jr), tuple(v/t for v in mr)


def sparams(Y, z0=50.0):
    """Scattering matrix of admittance matrix Y for reference impedance z0 (ohm)."""
    E = np.eye(len(Y))
    return np.linalg.solve(E + z0*Y, E - z0*Y)


class _Set:
    """One current set: kind 'J' or 'M'; face: its row control; sides [(region, sigma, tau)]; slot rows on
    triangles tri with signed local unknowns dof; N unknowns (off + 1 .. off + N); edge (u, v, t+, t-: global
    triangles) and flux of its edge unknowns."""

    def __init__(self, kind, face, sides, tri, dof, N, edge, flux):
        self.kind, self.face, self.sides, self.tri, self.dof = kind, face, sides, tri, dof
        self.N, self.edge, self.flux, self.off = N, edge, flux, 0
        self.own = None if tri is None else np.unique(tri)   # triangles of the set (also those without unknowns)
        self.zmap, self.zsh = (), None  # impedance J sets: m = sum c n x J_j over (j, c); open sheet Z/ETA0 (2 x 2)
        self.proj = False               # m by RT projection G^-1 X (CFIE, MFIE rows), else by the n x f twin
        self.ps = None                  # PS film set: (region b, Gamma scalar); zmap: its n x part (_f_ps)
        self.bc = None                  # impedance M set (RT unknowns): rows <t, M> = sum c <t, n x J_j> over (j, c)
        self.mown = None                # J set of impedance metal: index of its own-side M set (E_t = tau n x M)
        self.npe, self.npm = (), ()     # impedance M rows: normal polarisation, Eq. (npol): (set, coefficient)
        self.nps = None                 # closed open-form Stack sheet J set: Stack.npol weights (e, h)
        self.ms = None                  # sheet set of a film in an interface (_film): (a, mean J, mean M)
        self.ops = None                 # its operators (_npops)
        self.rows = 'field'             # coefficient rows (ROWS): 'field', 'gram' (bc) or 'sheet' (zsh)
        self.seam, self.base = {}, None    # seam sets by row weights (_seam); seam set: its set
        self.roww = None                # seam set: weights of its field rows {region: w} (_jrows)
        self.mix = ()                   # PS: regions with both rows, E and H at 1/2 (_psmix)

    def sigma(self, r):
        """Sign sigma of the set in region r; 0: no field in r."""
        return next((s for rr, s, _ in self.sides if rr == r and s), 0)


def _subset(kind, face, sides, S, idx, t0):
    """_Set on triangles idx of part S (first global triangle t0); no slot without unknowns."""
    dof, N, (xt, xd), edge, flux = en.unknowns(S.T[idx], S.P, S.p, S.curved)
    edge = np.concatenate([edge[:, :2], t0 + idx[edge[:, 2:]]], 1)
    tri = t0 + idx[np.concatenate([np.arange(len(idx)), xt]).astype(int)]
    dof = np.concatenate([dof, xd]).astype(np.int32)
    use = (dof != 0).any(1)
    st = _Set(kind, face, sides, tri[use], dof[use], N, edge, flux)
    st.own = t0 + idx
    return st


def _curved_frame(x, u):
    """Curved triangles x (nt, 18): monomial coefficients c (nt, 6, 3) and tangents y_u, y_v (nt, nq, 3)
    at reference points u (nq, 2)."""
    from geometry import NODES6, monomials
    c = np.einsum('mi,tic->tmc', np.linalg.inv(monomials(NODES6, 2)), x.reshape(-1, 6, 3))
    uu, vv = u[None, :, :1], u[None, :, 1:]
    return (c, c[:, None, 1] + 2*uu*c[:, None, 3] + vv*c[:, None, 4],
            c[:, None, 2] + uu*c[:, None, 4] + 2*vv*c[:, None, 5])


class Model:
    def __init__(self, k0, media):
        self.k0, self.media = k0, list(media)
        ke = [medium(k0, eps, mu) for eps, mu in media]
        self.k, self.eta = [k for k, _ in ke], [eta for _, eta in ke]
        self.parts, self._grams, self._gt, self._gm = [], {}, None, {}

    def add(self, S, face, label=None):
        """Surface S as face; its normal points to face.plus.  With label (nt,): face is a list and triangle t
        is face[label[t]] (_interface)."""
        if self.parts and (S.curved, S.p) != (self.parts[0][0].curved, self.parts[0][0].p):
            raise ValueError('all parts flat or all curved, one p')
        self.parts.append((S, [face] if label is None else list(face), None if label is None else np.asarray(label)))
        self._built = False

    def _interface(self, S, faces, label, t0, deembed=False):
        """Sets of one interface between regions a (plus) and b, partly covered by metal (PEC or GIBC) or PMC
        faces (system T, classic composite form): mean J and M (sigma 1, -1) on the PEN triangles; side
        currents J1, J2 on metal and M1, M2 on PMC (sigma 1 in one region).  Rim edges are junctions (_junctions).
        PEN ie PS, CPS: one-region rows on the mean sets; at a PEC or PMC rim the junction function takes the
        row of the region that the PS face tests (_jrows); beside GIBC: half the PMCHWT rows (_psmix).
        Opaque GIBC: RT M1, M2 per side too, rows <t, M_s> = sum c <t, n x J_j> (Eq. ifimp; rim M is a junction
        function tested by these rows); two-port GIBC: the same with c_sj from both J (shielding, J1 also in b
        and J2 in a with sigma 0), or _film if _sheetform(Z).  Rows: E1 + E2 and H1 + H2 on the mean sets, EFIE1,
        EFIE2 (dual: HFIE1, HFIE2) on the side sets.  An EFIE GIBC face is one all-metal interface (deembed
        True; opaque: one side may be -1, no set there)."""
        a, b = faces[0].plus, faces[0].minus
        if not (a != b and (min(a, b) >= 0 or faces[0].opaque)):
            raise ValueError('an interface needs two regions')
        if not all((F.plus, F.minus) == (a, b) and F.ie in ('EFIE',) + IES['PEN']*(F.type == 'PEN') for F in faces):
            raise ValueError('same regions, EFIE rows')
        kind = np.array([F.type for F in faces] + ['none'])[label]           # label -1: none (_groups)
        row = Face('PEN', a, b) if min(a, b) >= 0 else Face('PEC', a, b)
        pen = {(F.ie, F.alpha if F.ie == 'CPS' else 0) for F in faces if F.type == 'PEN'} or {('PMCHWT', 0)}
        if len(pen) > 1:
            raise ValueError('one PEN ie per interface')
        mrow = Face('PEN', a, b, *pen.pop()) if min(a, b) >= 0 else row      # rows of the mean sets
        imp = [faces[i] for i in np.unique(label) if i >= 0 and faces[i].type == 'GIBC']
        if len({_mkey(F) for F in imp}) > 1:
            raise ValueError('one GIBC law per interface call')
        if imp and 'PEC' in kind:
            raise ValueError('PEC and GIBC in one interface call')
        if imp and not imp[0].opaque:
            Z = self._zmat(imp[0], deembed)
            if _sheetform(Z):
                return self._film(S, t0, kind, imp[0], deembed)
        metal = np.isin(kind, ('PEC', 'GIBC'))
        mean = [(a, 1, 1), (b, -1, -1)]
        if imp and not imp[0].opaque:                          # J1 also in b, J2 also in a: columns only
            s1, s2 = [(a, 1, 1), (b, 0, 1)], [(b, 1, -1), (a, 0, -1)]
        else:
            s1, s2 = [(a, 1, 1)], [(b, 1, -1)]
        out, n0, bc = [], len(self.sets), None
        if imp:                                                # rows <t, M_s> = sum_j c_sj <t, n x J_j>, Eq. (ifimp)
            z = imp[0].law
            if imp[0].opaque:
                zs = self._zs(imp[0])
                bc = np.array([[-zs, 0], [0, zs]])
            else:                                              # shielding form: M_s maps both J
                bc = np.array([[-1, -1], [1, 1]])*Z
        isimp = metal & (bc is not None and bool(np.any(bc)))  # zero impedance = PEC: no M sets
        at = {}
        for key_, kd, sel, sides in ((None, 'J', kind == 'PEN', mean), (None, 'M', kind == 'PEN', mean),
                                     ('j1', 'J', metal, s1), ('j2', 'J', metal, s2),
                                     ('m1', 'M', isimp, [(a, 1, 1)]), ('m2', 'M', isimp, [(b, 1, -1)]),
                                     (None, 'M', kind == 'PMC', [(a, 1, 1)]), (None, 'M', kind == 'PMC', [(b, 1, -1)])):
            idx = np.flatnonzero(sel)
            if not len(idx) or sides[0][0] < 0:                 # no set on the -1 side
                continue
            at[key_] = n0 + len(out)
            out.append(_subset(kd, mrow if sides is mean else row, sides, S, idx, t0))
        if isimp.any():
            side = [(at['j' + k], at['m' + k], int(k) - 1) for k in '12' if 'm' + k in at]
            js = (at.get('j1'), at.get('j2'))
            for j, m, s_ in side:
                out[m - n0].bc = tuple((js[i], c) for i, c in enumerate(bc[s_]) if c != 0)
                out[m - n0].rows = 'gram'
                out[j - n0].mown = m
            if isinstance(z, Stack) and _closed(S.T[metal]):  # normal polarisation, Eq. (npol): no rim
                de = deembed if z.deembed is None else z.deembed
                e, h = z.npol(self.k0, self.media[b] if de and not imp[0].opaque else None)
                if imp[0].opaque:
                    for j, m, s_ in side:
                        out[m - n0].npe = ((j, e[0, 0] if s_ == 0 else -e[0, 0]),)
                else:                                          # row s: delta E_s; J_s - n x delta H_s in both rows
                    jj, mm = (at['j1'], at['j2']), (at['m1'], at['m2'])
                    for s_, sg in ((0, -1), (1, 1)):
                        out[mm[s_] - n0].npe = tuple(zip(jj, e[s_]))
                        out[mm[s_] - n0].npm = tuple(zip(mm, sg*(Z[s_] @ h)))
        return out

    def _film(self, S, t0, kind, face, deembed):
        """Mean + sheet form of a GIBC film in an interface (Eq. msheet): mean J, M (sigma 1, -1) on the PEN and
        film triangles, PMCHWT rows with the jump terms of the sheet; sheet J_s, M_s (sigma 1/2 in both regions)
        on the film, GSTC rows on side a (_sheet).  No rim unknowns of J_s, M_s (free sheet edge, also at junctions); M_s only if
        the sheet has two currents (_gstc).  PMC triangles keep their side sets."""
        a, b = face.plus, face.minus
        z = face.law
        de = deembed if not isinstance(z, Stack) or z.deembed is None else z.deembed
        Z = self._zmat(face, deembed)
        film, two, n0 = kind == 'GIBC', _gstc(Z)[0], len(self.sets)
        mean, sh = [(a, 1, 1), (b, -1, -1)], [(a, 0.5, 1), (b, 0.5, -1)]
        out = []
        dm = np.isin(kind, ('PEN', 'GIBC'))
        for kd, sel, sides in (('J', dm, mean), ('M', dm, mean), ('J', film, sh),
                               ('M', film & two, sh),
                               ('M', kind == 'PMC', [(a, 1, 1)]), ('M', kind == 'PMC', [(b, 1, -1)])):
            idx = np.flatnonzero(sel)
            if not len(idx):
                continue
            out.append(_subset(kd, Face('PEN', a, b), sides, S, idx, t0))
        J = out[2]
        J.zsh, J.ms, J.rows = Z, (a, n0, n0 + 1), 'sheet'
        if two:
            out[3].zsh, out[3].ms, out[3].rows = Z, J.ms, 'sheet'
        if isinstance(z, Stack) and two and _closed(S.T[film]):  # normal polarisation, Eq. (npsheet): no rim
            J.nps = z.npol(self.k0, self.media[b] if de else None)
        return out

    def _sets(self, S, face, t0, kinds, zmaps=((),), zsh=None):
        """Sets (kind, sides) of face on all triangles of S; zmaps, zsh: _impedance."""
        xt, xd = S.extra
        tri, dof = t0 + np.concatenate([np.arange(S.nt), xt]), np.concatenate([S.dof, xd])
        edge = np.concatenate([S.edge[:, :2], t0 + S.edge[:, 2:]], 1)
        new = [_Set(kd, face, sides, tri, dof, S.N, edge, S.flux) for kd, sides in kinds]
        for st, zm in zip(new, list(zmaps)*len(new)):
            st.zmap, st.zsh, st.proj = zm, zsh, bool(zm)        # CFIE/MFIE faces: m by RT projection
            st.rows = 'field' if zsh is None else 'sheet'
        return new

    @_form(['PEN'], [None], ['wall'], ['PMCHWT', 'PS', 'CPS'])
    def _f_pen(self, S, face, t0):
        """J and M shared by the sides (PS, CPS: the same mean sets, rows of one region each, _rows_field)."""
        sides = [(face.plus, 1, 1), (face.minus, -1, -1)]
        return self._sets(S, face, t0, [('J', sides), ('M', sides)])

    @_form(['PEC', 'PMC'], [None], ['side', 'wall'], ['EFIE', 'MFIE', 'CFIE'])
    @_form(['PEC', 'PMC'], [None], ['sheet'], ['EFIE'])
    def _f_wall(self, S, face, t0):
        """PEC: J (PMC: M) per side in field; sheet: one."""
        kd = 'J' if face.type == 'PEC' else 'M'
        if face.place == 'sheet':
            return self._sets(S, face, t0, [(kd, [(face.plus, 1, 1)])])
        return self._sets(S, face, t0, [(kd, [(r, 1, tau)]) for r, tau in ((face.plus, 1), (face.minus, -1))
                                        if r >= 0])

    @_form(['GIBC'], ['opaque'], ['side', 'wall'], ['EFIE'])
    @_form(['GIBC'], ['twoport'], ['wall'], ['EFIE'])
    def _f_metal(self, S, face, t0):
        """EFIE GIBC: one all-metal interface (_interface: side M and Gram rows, or mean + sheet)."""
        return self._interface(S, [face], np.zeros(S.nt, int), t0, True)

    @_form(['GIBC'], ['opaque'], ['side'], ['MFIE', 'CFIE'])
    @_form(['GIBC'], ['twoport'], ['wall'], ['MFIE', 'CFIE'])
    @_form(['GIBC'], ['opaque', 'twoport'], ['sheet'], ['EFIE'])
    def _f_map(self, S, face, t0):
        """GIBC by J with projected m (MFIE, CFIE), or open sheet (GSTC rows)."""
        kinds, zmaps, zsh = self._impedance(face, len(self.sets))
        new = self._sets(S, face, t0, kinds, zmaps, zsh)
        if zsh is not None and isinstance(face.law, Stack) and len(new) == 2 and not face.opaque and _closed(S.T):
            new[0].nps = face.law.npol(self.k0, self.media[face.minus] if face.law.deembed is not False else None)
        return new

    @_form(['GIBC'], ['twoport'], ['wall'], ['PS'])
    def _f_ps(self, S, face, t0):
        """Two-port film, PS: J_a, M_a with the PEN PS rows (E_a, H_b).  Side b by the law, x_b = -Gamma x_a
        (q = 0: no source in the film), Gamma = ABCD of the film: J_b = -(A J_a - C n x M_a), M_b = -(D M_a +
        B n x J_a).  A, D scale the region-b columns; the n x parts are projected twins (zmap, Eq. ibcP)."""
        (A, B), (C, D) = self._gamma(face)
        sides, n0 = [(face.plus, 1, 1), (face.minus, -1, -1)], len(self.sets)
        new = self._sets(S, Face('PEN', face.plus, face.minus, 'PS'), t0, [('J', sides), ('M', sides)],
                         [((n0, B),), ((n0 + 1, -C),)])
        new[0].ps, new[1].ps = (face.minus, A), (face.minus, D)
        return new

    def _gamma(self, face):
        """Gamma of a two-port law for J and m = M/ETA0: [[A, B/ETA0], [C ETA0, D]] = [[z11, det z], [1, z22]]/z12.
        Stack: its ABCD (de-embedded as _zmat), finite at Z12 -> infinity (no film: identity)."""
        z = face.law
        if isinstance(z, Stack):
            G = z.abcd(self.k0, self.media[face.minus] if z.deembed is not False else None)
            return G*np.array([[1, 1/ETA0], [ETA0, 1]])
        z = self._zmat(face)
        return np.array([[z[0, 0], np.linalg.det(z)], [1, z[1, 1]]])/z[0, 1]

    def _twin(self, B, r):
        """Column set B in region r: scale of its current, kind of its projected twin (None: no twin)."""
        if B.ps is None:
            return 1, 'M' if B.zmap else None
        return (B.ps[1], 'MJ'[B.kind == 'M']) if r == B.ps[0] else (1, None)

    def build(self):
        """All triangles in one surface; current sets, slots per region, coefficient tables."""
        S0 = self.parts[0][0]
        self.curved, self.p, self.nbf = S0.curved, S0.p, S0.nbf
        self._grams, self._gt, self._gm = {}, None, {}
        x = np.concatenate([S.x for S, _, _ in self.parts])
        if len(self.parts) > 1:                                # shared vertices bitwise equal (kernel classes)
            P = np.concatenate([S.P for S, _, _ in self.parts])
            gid = _merge(P, 1e-9*(np.ptp(P, 0).max() or 1.0))
            first = np.full(gid.max() + 1, len(P))
            np.minimum.at(first, gid, np.arange(len(P)))
            v0 = np.cumsum([0] + [len(S.P) for S, _, _ in self.parts])
            V = np.concatenate([P[first[gid[v0[f] + S.T]]] for f, (S, _, _) in enumerate(self.parts)])
            x = x.reshape(len(x), -1, 3).copy()
            x[:, :3] = V
            x = x.reshape(len(x), -1)
        tab = S0.tab if self.curved else np.concatenate([S.tab for S, _, _ in self.parts])
        self.t0 = np.cumsum([0] + [S.nt for S, _, _ in self.parts])
        nt = self.t0[-1]
        ident = np.arange(1, nt*self.nbf + 1, dtype=np.int32).reshape(nt, self.nbf)
        self.S = en.Surface(x, tab, ident, nt*self.nbf, self.p, self.curved, S0.fam)
        self.sets = []
        for f, (S, faces, label) in enumerate(self.parts):
            t0 = self.t0[f]
            if label is not None:
                for lb in _groups(faces, label):                # one interface call per metal (type, law)
                    self.sets += self._interface(S, faces, lb, t0)
                continue
            self.sets += faces[0].form(self, S, faces[0], t0)
        nj = self._junctions()
        off = 0
        for st in self.sets:
            st.off, off = off, off + st.N
        for st in self.sets:                                   # junction unknowns after all sets
            for row, a, n, sg in st.jdof:
                st.dof[row, a] = sg*(off + n + 1 - st.off)
        self.N, self.nset, ncls, nreg = off + nj, off, len(self.sets), len(self.k)
        self.slots = []
        for r in range(nreg):
            tri, cls, dof = [], [], []
            for c, st in enumerate(self.sets):
                if any(rr == r for rr, _, _ in st.sides):
                    d = st.dof.astype(np.int64)
                    tri.append(st.tri)
                    cls.append(np.full(len(d), c))
                    dof.append(np.where(d != 0, np.sign(d)*(np.abs(d) + st.off), 0))
            if tri:
                tri, cls, dof = np.concatenate(tri), np.concatenate(cls), np.concatenate(dof)
                o = np.argsort(tri, kind='stable')
                self.slots.append((tri[o], cls[o], dof[o]))
            else:
                self.slots.append((np.zeros(0, int), np.zeros(0, int), np.zeros((0, self.nbf), int)))
        self.coef = np.zeros((nreg, ncls, ncls, 12), complex)  # source f; n x f slots unused (engine layout)
        self.cproj = np.zeros((nreg, ncls, ncls, 6), complex)  # projected impedance m of column set b
        self.wrhs = np.zeros((nreg, ncls, 4), complex)          # weights of <t,E>/ETA0, <t,H>, <nxt,E>/ETA0, <nxt,H>
        for r in range(nreg):
            for a, A in enumerate(self.sets):
                sa = [(s, t) for rr, s, t in A.sides if rr == r and s]
                if not sa:
                    continue
                ROWS[A.rows](self, r, a, A, sa[0])
        for c, A in enumerate(self.sets):                      # film: mean rows get the sheet jumps, Eq. (msheet)
            if A.ms is not None:
                ra, jm, mm = A.ms
                row = mm if A.kind == 'J' else jm              # n x (H_a - H_b) = J_s, (E_a - E_b)_t = n x M_s
                self.coef[ra, row, c, IK] -= 2*self.coef[:, row, c, IK].sum()
        self._built = True

    def _rows_gram(self, r, a, A, sa):
        """Rows of an impedance M set: <t, M> - sum c <t, n x J_j>."""
        self.coef[r, a, a, INK] = 1.0
        for j, cj in A.bc:
            self.coef[r, a, j, IK] -= cj

    def _rows_field(self, r, a, A, sa):
        """Field rows of set a (side sa = (sigma, tau)) against the sets in region r: PMCHWT, EFIE, MFIE, CFIE;
        PS, CPS: J row in the plus region only (E, CPS: E and n x H), M row in the minus region only (H); a
        set at a junction edge that is not plain (metal rims too): both rows in both regions at 1/2 (_psmix,
        _roww)."""
        w = self._roww(A, r)
        if not w:
            return
        self.wrhs[r, a] = w*np.array(self._row(A, r, *sa))
        for b, B in enumerate(self.sets):
            sb = B.sigma(r)
            if not sb:
                continue
            same = (a if A.base is None else A.base) == (b if B.base is None else B.base)
            g, tw = self._twin(B, r)
            far = 1 - 2*(A.face.ie in ('PS', 'CPS'))        # one region: trace from the far side (no field)
            self.coef[r, a, b, :6] = w*g*self._pair(A, B, r, sa[0]*sb, sa[1], same)
            self.coef[r, a, b, IK] *= far
            if A.mown == b:                                 # E_t = tau n x M on the side of A
                self.coef[r, a, b, IK] += sa[1]
            if tw:                                          # twin of B (RT projection): K jump, E_t
                cM = self._pair(A, B, r, sa[0]*sb, sa[1], False, tw)
                cM[IK] *= far
                cM[IK] += self._weights(A, r)[0]*sa[1] if a == b and B.ps is None else 0
                self.cproj[r, a, b] = w*cM

    @staticmethod
    def _roww(A, r):
        """Weight of the field row of set A in region r.  PS, CPS: 1 for the J row in the plus region and the
        M row in the minus region, else 0; a region in A.mix (_psmix): 1/2 for both.  Seam set: its weights
        roww.  Other rows: 1."""
        if A.roww is not None:
            return A.roww.get(r, 0.0)
        if A.face.ie in ('PS', 'CPS'):
            on = r in A.mix or r == (A.face.plus if A.kind == 'J' else A.face.minus)
            return on*(0.5 if r in A.mix else 1.0)
        return 1.0

    @staticmethod
    def _cps(A, r):
        """True if the row of set A in region r is the combined CPS row: CPS J row, r not mixed."""
        return A.face.ie == 'CPS' and A.kind == 'J' and r not in A.mix

    def _rows_sheet(self, r, a, A, sa=None):
        """Row a of a GIBC sheet, open or film (set J, then set M; side a limits; z = Z/ETA0, Eq. (gstc)):
        J row  D E_a = det(z) J + (z11 - z12) n x M   (E_a = z12 J if z = c ones),
        M row  D H_a = M + (z12 - z22) n x J,  D = z11 - z12 - z21 + z22; rows over max |coefficient|."""
        if A.ms is not None and r != A.ms[0]:                  # film: rows on side a only
            return
        z, j = A.zsh, a if A.kind == 'J' else a - 1
        g = _gstc(z)
        two, (w, cs, cx) = g[0], g[1 if A.kind == 'J' else 2]
        self.wrhs[r, a] = [w, 0, 0, 0] if A.kind == 'J' else [0, w, 0, 0]
        for b, B in enumerate(self.sets):
            sb = B.sigma(r)
            if not sb:
                continue
            g, tw = self._twin(B, r)
            self.coef[r, a, b, :6] = g*self._scol(A, r, sb, B.kind == 'J')
            if tw:                                             # projected twin (m of a CFIE/MFIE face; PS film)
                self.cproj[r, a, b] = self._scol(A, r, sb, tw == 'J')
        if A.kind == 'J':
            self.coef[r, a, j, INK] += cs                      # <t, J>
            if two:
                self.coef[r, a, j + 1, IK] += cx               # <t, n x M>
        else:
            self.coef[r, a, a, INK] += cs                      # <t, M>
            self.coef[r, a, j, IK] += cx                       # <t, n x J>

    def _scol(self, A, r, s, bJ):
        """Coefficients (L, nL, K, nK, i4K, i4nK) of sheet row set A (side a, region r) against a J (bJ) or M
        source of sign s: E_a = eta L J + K M, H_a = -K J + L M/eta, times the row weight of _gstc."""
        c, e = np.zeros(6, complex), self.eta[r]/ETA0
        w = _gstc(A.zsh)[1 if A.kind == 'J' else 2][0]
        if A.kind == 'J':
            c[L], c[K] = w*s*(e if bJ else 0), w*s*(0 if bJ else 1)
        else:
            c[K], c[L] = w*s*(-1 if bJ else 0), w*s*(0 if bJ else 1/e)
        c[IK] = -0.5*c[K]
        return c

    def _junctions(self):
        """Edges whose triangles differ in their sets (parts; rims of metal in an interface; vertices merged
        within 1e-9 of the model size): the edge unknowns of the sets there give way to junction functions, a
        +-1 basis (per Gauss point q) of the half fluxes that leave no line charge in any region: the sum of
        sigma s over the J (M) halves that face region r is 0; film sheet halves are 0.  Dielectric edge: one
        J, one M; metal only: m - 1.  Rows of a function: _jrows; PS faces: _psmix.  Refused: a set with a
        projected m (MFIE, CFIE GIBC, PS film: the projection has no junction part) and an open sheet (GSTC
        rows).  Sets get jdof (row, slot, n, sign).  Returns the number of functions."""
        for st in self.sets:
            st.jdof, st.jtaken = [], set()
        P = np.concatenate([S.P for S, _, _ in self.parts])
        gid = _merge(P, 1e-9*(np.ptp(P, 0).max() or 1.0)) if len(self.parts) > 1 else np.arange(len(P))
        v0 = np.cumsum([0] + [len(S.P) for S, _, _ in self.parts])
        tv = np.concatenate([gid[v0[f] + S.T] for f, (S, _, _) in enumerate(self.parts)])     # (nt, 3)
        sig = np.zeros((len(tv), len(self.sets)), bool)         # sets of each triangle
        for c, st in enumerate(self.sets):
            sig[st.own, c] = True
        tsig = np.unique(sig, axis=0, return_inverse=True)[1].ravel()
        e = np.sort(tv[:, [[1, 2], [2, 0], [0, 1]]], axis=2).reshape(-1, 2)
        u, n = np.unique(np.unique(np.column_stack([e, np.repeat(tsig, 3)]), axis=0)[:, :2], axis=0,
                         return_counts=True)
        junc = {tuple(k) for k in u[n > 1]}
        if not junc:
            return 0
        key = lambda t, l: tuple(sorted((tv[t, (l + 1) % 3], tv[t, (l + 2) % 3])))
        halves = {k: [] for k in junc}                         # (set, triangle, edge l, global u < v)
        for c, st in enumerate(self.sets):
            hit = [(t, l) for t in st.own for l in range(3) if key(t, l) in junc]
            if not hit:
                continue
            if st.proj or not (st.zsh is None or st.ms):
                raise ValueError('MFIE, CFIE, PS GIBC or open sheet at a junction edge')
            keep = np.ones(st.N + 1, bool)                    # drop the edge unknowns at junction edges
            for i, (_, _, tp, tm) in enumerate(st.edge):
                ka = set(tv[tp]) & set(tv[tm])
                keep[i + 1] = not (len(ka) == 2 and tuple(sorted(ka)) in junc)
            new = np.where(keep, np.cumsum(keep) - 1, 0)
            st.dof = (np.sign(st.dof)*new[np.abs(st.dof)]).astype(np.int32)
            ke = keep[1:len(st.edge) + 1]
            st.edge, st.flux, st.N = st.edge[ke], st.flux[ke], int(keep[1:].sum())
            for t, l in hit:
                halves[key(t, l)].append((c, t, l, tv[t, (l + 1) % 3] < tv[t, (l + 2) % 3]))
        self._psmix(halves)
        p, nj = self.p, 0
        for hs in halves.values():
            sides = [{r: s for r, s, _ in self.sets[c].sides if s} for c, _, _, _ in hs]
            regions = sorted({r for sd in sides for r in sd})
            rows = [[sd.get(r, 0)*(self.sets[c].kind == kd) for (c, _, _, _), sd in zip(hs, sides)]
                    for kd in 'JM' for r in regions]
            rows += [[int(i == k) for i in range(len(hs))] for k, (c, _, _, _) in enumerate(hs)
                     if self.sets[c].ms]                       # film J_s, M_s: free sheet edge at every rim
            vecs = _nullspace(rows, len(hs))
            for vec, sets in zip(vecs, self._jrows([c for c, _, _, _ in hs], sides, vecs)):
                for q in range(p):
                    for (_, t, l, fwd), c, sg in zip(hs, sets, vec):
                        if sg:
                            self._jslot(self.sets[c], t, l*p + (q if fwd else p - 1 - q), nj, sg)
                    nj += 1
        for st in self.sets:
            use = (st.dof != 0).any(1)
            use[[r for r, _, _, _ in st.jdof]] = True
            idx = np.cumsum(use) - 1
            st.tri, st.dof = st.tri[use], st.dof[use]
            st.jdof = [(int(idx[r]), a, n, sg) for r, a, n, sg in st.jdof]
        return nj

    def _psmix(self, halves):
        """PS and CPS sets with both rows (st.mix), Eq. (psmix).  One-region rows need a full test space on
        the boundary of each region.  They stay at a plain edge: all halves are of one PS face (same plus
        and minus regions, ie, alpha; one face in parts).  At each other junction edge (metal rim, three or
        more regions, opposite normals, PS beside CPS, any other face) the PS sets, and the sets that plain
        edges join to them, take the E and the H row of both regions at 1/2: half the PMCHWT rows (CPS: no
        n x H term)."""
        par, hit = {}, set()

        def find(i):
            while par.setdefault(i, i) != i:
                par[i] = i = par[par[i]]
            return i

        for hs in halves.values():
            ps = [c for c, _, _, _ in hs if self.sets[c].face.ie in ('PS', 'CPS')]
            for c in ps:
                par[find(c)] = find(ps[0])
            F = {(f.plus, f.minus, f.ie, f.alpha if f.ie == 'CPS' else 0) for f in (self.sets[c].face for c in ps)}
            if len(F) > 1 or ps and len(ps) < len(hs):
                hit.update(ps)
        hit = {find(c) for c in hit}
        for c in list(par):
            if find(c) in hit:
                self.sets[c].mix = (self.sets[c].face.plus, self.sets[c].face.minus)

    def _jrows(self, cs, sides, vecs):
        """Row sets of the junction functions vecs of one edge (halves: sets cs, sides {region: sigma}): one
        list of sets per function.  Rule (Eq. jrow): a function restricted to one region has no line
        charge, so one row weight per region gives no line term.
        1. In each region the halves of the function have equal rows (_tag): each half keeps its set.
        2. Else the function takes the field row alone, E (J) or H (M), in each of its regions (PMCHWT row;
           metal: EFIE row).  A half with other rows moves to a seam set (_seam).  PS halves here are mixed
           (_psmix), so no region lacks a row.
        A function with an impedance M half keeps its sets: its row is the Gram row alone (_bcrows)."""
        out = []
        for vec in vecs:
            hv = [(self.sets[c], sd) for c, sd, sg in zip(cs, sides, vec) if sg]
            tags = {}
            for st, sd in hv:
                for r in sd:
                    tags.setdefault(r, set()).add(self._tag(st, r))
            if all(len(tg) == 1 for tg in tags.values()) or any(st.rows != 'field' for st, _ in hv):
                out.append(cs)
                continue
            out.append([self._seam(c, {r: 1.0 for r in sd})
                        if sg and any(self._tag(self.sets[c], r) != 1.0 for r in sd) else c
                        for c, sd, sg in zip(cs, sides, vec)])
        return out

    def _tag(self, st, r):
        """Row of set st in region r as a tag: the weight (float) of its E (J) or H (M) field row; with an
        n x part (CPS, MFIE, CFIE): (type, kind, alpha).  Equal tags are equal rows."""
        F = st.face
        if F.ie in ('PS', 'CPS'):
            w = self._roww(st, r)
            return (F.type, 'CPS', F.alpha) if w and self._cps(st, r) else float(w)
        if F.ie in ('MFIE', 'CFIE'):
            return F.type, 'CFIE', 0.0 if F.ie == 'MFIE' else F.alpha
        return 1.0

    def _seam(self, c, w):
        """Seam set of set c with the field rows w {region: weight} (made once per w): the currents of c, no
        unknowns of its own.  It holds the junction halves of c whose rows differ from the rows of the
        function (_jrows): a half tested by its own row leaves a line term.  Rows: E (J) or H (M) alone,
        extinction trace (PEN: the PS sign)."""
        st = self.sets[c]
        F = st.face
        key = tuple(sorted(w.items()))
        if key not in st.seam:
            face = Face(F.type, F.plus, F.minus, 'PS' if F.type == 'PEN' else 'EFIE')
            new = _Set(st.kind, face, st.sides, np.zeros(0, st.tri.dtype),
                       np.zeros((0, st.dof.shape[1]), np.int32), 0, st.edge[:0], st.flux[:0])
            new.own, new.base, new.jdof, new.jtaken, new.roww = np.zeros(0, int), c, [], set(), dict(w)
            st.seam[key] = len(self.sets)
            self.sets.append(new)
        return st.seam[key]

    @staticmethod
    def _jslot(st, t, a, n, sg):
        """Junction unknown n (sign sg) on slot a of triangle t of set st: a free row of t, else a new row."""
        for r in np.flatnonzero(st.tri == t):
            if st.dof[r, a] == 0 and (r, a) not in st.jtaken:
                break
        else:
            st.tri = np.append(st.tri, t)
            st.dof = np.vstack([st.dof, np.zeros((1, st.dof.shape[1]), np.int32)])
            r = len(st.tri) - 1
        st.jdof.append((int(r), a, n, sg))
        st.jtaken.add((int(r), a))

    def _zmat(self, face, deembed=True):
        """GIBC Z/ETA0 of a face.  A Stack face is de-embedded by its side-b region (Stack.abcd: mesh on the
        side-a surface); metal in an interface is not (foil on the PEN surface); Stack.deembed overrides."""
        z = face.law
        if face.opaque:                                        # each side sees Zs
            return self._zs(face)*np.eye(2)
        if isinstance(z, Stack):
            deembed = deembed if z.deembed is None else z.deembed
            Z = z.z(self.k0, self.media[face.minus] if deembed else None)/ETA0
        else:
            Z = np.asarray(z, complex)*np.ones((2, 2))/ETA0
        if not np.allclose(Z, Z.T, rtol=1e-12, atol=0):
            raise ValueError('GIBC Z must be symmetric (reciprocal)')
        return Z

    def _zs(self, face):
        """Zs/ETA0 of an opaque law."""
        z = face.law
        return (z.zs(self.k0) if isinstance(z, Stack) else complex(z))/ETA0

    def _impedance(self, face, n0):
        """Current sets (kind, sides), maps m = sum c n x J_j and sheet Zsh/ETA0 of a GIBC face; set indices
        from n0.  A side of a two-port set in the other region has sigma 0 (columns only)."""
        if face.place == 'side':
            zs = self._zs(face)
            r, tau = (face.plus, 1) if face.plus >= 0 else (face.minus, -1)
            return [('J', [(r, 1, tau)])], [((n0, -tau*zs),)], None
        Z = self._zmat(face)
        a, b = face.plus, face.minus
        if a == b:                                             # open sheet: total J and M, Eq. (gstc)
            return [('J', [(a, 1, 1)])] + ([('M', [(a, 1, 1)])] if _gstc(Z)[0] else []), [()], Z
        return ([('J', [(a, 1, 1), (b, 0, 1)]), ('J', [(b, 1, -1), (a, 0, -1)])],
                [((n0, -Z[0, 0]), (n0 + 1, -Z[0, 1])), ((n0, Z[1, 0]), (n0 + 1, Z[1, 1]))], None)

    def _weights(self, A, r):
        """(w1, w2): weights of the field IE and of the n x field IE of a PEC or PMC row in region r."""
        face, rho = A.face, self.eta[r]/ETA0
        rho = rho if A.kind == 'J' else 1/rho
        al = dict(EFIE=1.0, MFIE=0.0, CFIE=face.alpha, CPS=face.alpha)[face.ie]
        return al, (1 - al)*rho

    def _row(self, A, r, sig, tau):
        face = A.face
        if face.type == 'PEN' and not self._cps(A, r):
            return [sig, 0, 0, 0] if A.kind == 'J' else [0, sig, 0, 0]
        w1, w2 = self._weights(A, r)
        return [w1, 0, 0, -tau*w2] if A.kind == 'J' else [0, w1, tau*w2, 0]

    def _pair(self, A, B, r, s, tau, same, bkind=None):
        """Coefficients (L, nL, K, nK, i4K, i4nK) of row set A against column set B (as bkind) in region r;
        s: sigma_A sigma_B; tau: side of A (+1 normal side)."""
        c = np.zeros(6, complex)
        e, bJ = self.eta[r]/ETA0, (bkind or B.kind) == 'J'
        if A.face.type == 'PEN' and not self._cps(A, r):
            w1, w2 = 1.0, 0.0
        else:
            w1, w2 = self._weights(A, r)
        if A.kind == 'J':                                      # E rows: eta L J + K M, over ETA0
            c[L] += w1*s*(e if bJ else 0)
            c[K] += w1*s*(0 if bJ else 1)
            c[NK] += w2*tau*s*(1 if bJ else 0)                 # <n x t, H>: K J - L M/eta
            c[NL] += w2*tau*s*(0 if bJ else -1/e)
        else:                                                  # H rows: -K J + L M/eta
            c[K] += w1*s*(-1 if bJ else 0)
            c[L] += w1*s*(0 if bJ else 1/e)
            c[NL] += w2*tau*s*(e if bJ else 0)                 # <n x t, E>: eta L J + K M
            c[NK] += w2*tau*s*(0 if bJ else 1)
        c[IK] = -0.5*tau*c[K]                                  # jump of K on the side of A
        c[INK] = -0.5*tau*c[NK] + (w2 if same else 0)          # and <t, J> (<t, M>) of the n x IE
        return c

    def fill(self, order=0, nthreads=0):
        """Z (N, N) complex, Fortran order; self.sec: pair and assembly seconds.  The fields of the projected m
        (Eq. ibcP) come in row stripes and the sheet mean fields (Eq. npsheet) in column stripes of at most
        STRIPE bytes (_stripes) and go into Z at once: no second matrix.  Both in one region: row stripes."""
        if not self._built:
            self.build()
        Z = np.zeros((self.N, self.N), complex, order='F')
        pro = self.cproj.any()
        nps = [a for a, A in enumerate(self.sets) if A.nps is not None]
        c2 = self.cproj if pro else self._cavg(nps)            # stripe coefficients: m fields, else mean fields
        cw, cs = (self._cavg(nps, True), self._cavg(nps)) if pro and nps else (None, None)
        sec = np.zeros(2)
        for r in range(len(self.k)):
            rows = np.zeros((len(self.k), 2), np.int32)
            if not (c2[r].any() or (cs is not None and (cw[r].any() or cs[r].any()))):
                rows[r, 1] = len(self.slots[r][0])                 # all rows of the region, no stripe
                sec += en.fill(Z, self.S, self.k, self.slots, self.coef, order, nthreads, rows=rows)
                continue
            if not pro:                                         # sheet mean fields: column stripes
                on = np.flatnonzero(c2[r].any(axis=(1, 2)))     # row sets with mean fields
                tri, cls, dof = self.slots[r]
                v = np.unique(np.abs(dof[np.isin(cls, on)]))
                v = v[v > 0] - 1                                # rows of the stripe
                rmap = np.full(self.N, -1, np.int32)
                rmap[v] = np.arange(len(v))
                rows[r, 1] = len(tri)
                cols = np.zeros_like(rows)
                for g0, g1, u in self._stripes(r, len(v)):
                    cols[r] = g0, g1
                    cmap = np.full(self.N, -1, np.int32)
                    cmap[u] = np.arange(len(u))
                    st = np.zeros((len(v), len(u)), complex, order='F')
                    sec += en.fill(Z, self.S, self.k, self.slots, np.concatenate([self.coef, c2], -1), order,
                                   nthreads, None, st, rows, rmap, cols, cmap)
                    for a in nps:
                        self._npsheet(Z, a, st, u, rmap)
                continue
            for g0, g1, u in self._stripes(r):
                rows[r] = g0, g1
                rmap = np.full(self.N, -1, np.int32)
                rmap[u] = np.arange(len(u))

                cf = [self.coef, c2] + ([cw, cs] if pro and nps else [])
                st = [np.zeros((len(u), self.N), complex, order='F') for _ in cf[1:]]
                sec += en.fill(Z, self.S, self.k, self.slots, np.concatenate(cf, -1), order, nthreads, None, st,
                               rows, rmap)                         # one pass: Z and every stripe
                if pro:                                            # Z_J += c Z_M G^-1 X
                    self._project(Z, st[0], u)
                if pro and nps:                                    # sheet mean fields with m projected
                    self._project(st[2], st[1])
                st = st[-1]
                for a in nps:
                    self._npsheet(Z, a, st, u)
        for a in nps:
            self._npsheet(Z, a)
        self.sec = tuple(sec)
        self._bcrows(Z)                                         # last: rim rows are Gram rows only
        self._npol(Z)
        return Z

    def _stripes(self, r, n=None):
        """Stripes of region r: (g0, g1, u), triangle groups [g0, g1) of its slots and their unknowns u
        (0-based, sorted); at most STRIPE bytes of n (None: N) entries per unknown (one group at least)."""
        tri, _, dof = self.slots[r]
        g = np.flatnonzero(np.r_[True, tri[1:] != tri[:-1], True])
        nmax, g0 = max(1, STRIPE//(16*max(1, self.N if n is None else n)*self.nbf)), 0     # slots per stripe
        while g0 < len(g) - 1:
            g1 = max(g0 + 1, int(np.searchsorted(g, g[g0] + nmax, 'right')) - 1)
            u = np.unique(np.abs(dof[g[g0]:g[g1]]))
            yield g0, g1, u[u > 0] - 1
            g0 = g1

    def _project(self, Z, Zm, u=None):
        """Z[u] += c Z_M G^-1 X over the sets with a projected m (CFIE, MFIE impedance faces, Eq. ibcP); Z_M:
        row stripe of the rows u of Z (None: Z is a stripe of the same rows)."""
        for B in self.sets:
            if B.proj:
                lu, X = self._gram(B)
                lu.project(X, Zm, B.off, Z, [(self.sets[j].off, cj) for j, cj in B.zmap], u)

    @staticmethod
    def _mat(R, K, V, shape):
        """Matrix of the triplets: sparse with scipy, else dense."""
        try:
            import scipy.sparse as sp
            return sp.csc_matrix((V, (R, K)), shape=shape)
        except ImportError:
            M = np.zeros(shape, complex)
            np.add.at(M, (R, K), V)
            return M

    @staticmethod
    def _solver(G):
        """V -> G^-1 V: sparse LU of a sparse G in the engine (threads), else dense."""
        if hasattr(G, 'tocsc'):
            return en.Gram(G).solve
        return lambda V: np.linalg.solve(G, V)

    def _npol(self, Z):
        """Normal-polarisation terms of impedance M rows, Eq. (npol): -c X G^-1 D x_j/(i k0) per (j, c) in npe
        (n x grad by RT projection), c D x_j/(i k0) per (j, c) in npm; D = <div t, div f>; column blocks of at
        most STRIPE bytes."""
        for A in self.sets:
            if not (A.npe or A.npm):
                continue
            if A.npe:
                X, solve = self._gmat(A, A, 1)[0], self._lu(A)
            for j, c in A.npe:
                Dm, ca, cc = self._gmat(A, self.sets[j], 2)
                nb = max(1, STRIPE//(16*len(ca)))
                for c0 in range(0, len(cc), nb):
                    P = X @ solve(_dense(Dm[:, c0:c0 + nb]))
                    P *= -(c/(1j*self.k0))                     # in place: no temporaries of the stripe
                    _add(Z, ca, cc[c0:c0 + nb], P)
            for j, c in A.npm:                                  # sparse: nonzeros only
                Dm, ca, cc = self._gmat(A, self.sets[j], 2)
                D = Dm.tocoo() if hasattr(Dm, 'tocoo') else None
                if D is None:
                    _add(Z, ca, cc, c/(1j*self.k0)*Dm)
                else:
                    Z[ca[D.row], cc[D.col]] += c/(1j*self.k0)*D.data

    def _gmat(self, A, C, q):
        """<f_A, T_q f_C> (q: 0 <f, f>, 1 <f, n x f>, 2 <div f, div f>) as a _mat, with its unknown rows and
        columns (cached per build)."""
        key = (id(A), id(C), q)
        if key not in self._gm:
            R, K, V, ca, cc = self._triplets(A, C, q)
            self._gm[key] = (self._mat(R, K, V, (len(ca), len(cc))), ca, cc)
        return self._gm[key]

    def _lu(self, A):
        """G^-1 of set A (_solver of <f, f>; cached per build)."""
        key = (id(A), 'lu')
        if key not in self._gm:
            self._gm[key] = self._solver(self._gmat(A, A, 0)[0])
        return self._gm[key]

    def _cavg(self, nps, proj=False):
        """Z_M coefficients of the sheets nps: J row <n x t, H>, M row <n x t, E>/ETA0, mean of the two sides
        (no jump term), sources of all sets in the region (film, _film: both regions, mean = sum of the
        principal values); proj: the coefficients of the projected m of CFIE/MFIE sets (as M sources)."""
        c = np.zeros_like(self.cproj)
        for a, r in [(a, r) for a in nps for r, _, _ in self.sets[a].sides]:
            e = self.eta[r]/ETA0
            for b, B in enumerate(self.sets):
                sb = B.sigma(r)
                if not sb or proj and not B.proj:
                    continue
                if not proj and B.kind == 'J':
                    c[r, a, b, NK], c[r, a + 1, b, NL] = sb, sb*e
                else:                                           # M source, or projected m
                    c[r, a, b, NL], c[r, a + 1, b, NK] = -sb/e, sb
        return c

    def _npops(self, a):
        """Sheet J set a (M set a + 1): rows ia, ib; G^-1 (solve), X, D (_mat); row weights w; mean and half
        difference of alpha, beta (cached)."""
        A, B = self.sets[a], self.sets[a + 1]
        if A.ops is None:
            (X, ia, _), (D, _, _) = (self._gmat(A, A, q) for q in (1, 2))
            ib = self._space(B)[0]
            assert np.array_equal(ib - B.off, ia - A.off)
            z, (e, h) = A.zsh, A.nps
            n, d, det = np.abs(z).max(), z[0, 0] - 2*z[0, 1] + z[1, 1], z[0, 0]*z[1, 1] - z[0, 1]**2
            s = max(abs(d), abs(det), abs(z[0, 0] - z[0, 1]))/n                 # row scales of _gstc
            t = max(abs(d), 1, abs(z[0, 1] - z[1, 1]))/n
            ik, za, zb = 1j*self.k0*n, z[0, 0] - z[0, 1], z[1, 1] - z[0, 1]
            c = ((zb*e[0] - za*e[1])/(-ik*s), det*(h[0] + h[1])/(ik*s),         # J row: delta E, n x delta H
                 (e[0] + e[1])/(-ik*t), (za*h[0] - zb*h[1])/(-ik*t))            # M row: n x delta E, delta H
            A.ops = (ia, ib, self._lu(A), X, D, [((v[0] + v[1])/2, (v[0] - v[1])/2) for v in c])
        return A.ops

    def _npsheet(self, Z, a, st=None, u=None, rmap=None):
        """Normal-polarisation rows of a closed Stack sheet in the open form (J set a, M set a + 1; rows of
        _rows_sheet), Eq. (npsheet).  Side currents from the mean scattered fields (rows <n x t, H>,
        -<n x t, E>): Delta = J1 - J2 = 2 n x H, Sigma = m1 - m2 = -2 n x E/ETA0 by RT projection G^-1;
        per weight pair (mean, half difference) of _npops: De = D (mean j + dif Delta), Dm = D (mean m + dif Sigma);
        J row + De + X G^-1 Dm, M row + X G^-1 De + Dm.  st: stripe of the mean fields: the Delta, Sigma terms;
        None: the j, m terms (once).  Column stripe (rmap: row of st of each unknown; u: its columns of Z): G^-1
        acts on the columns, sparse.  Row stripe (rows u of Z): the columns of D G^-1 of these rows, dense.
        Column blocks of at most STRIPE bytes."""
        ia, ib, solve, X, D, (jj, jm, mj, mm) = self._npops(a)         # (mean, half difference) weights
        nb = max(1, STRIPE//(16*len(ia)))
        if st is None:
            for c0 in range(0, len(ia), nb):
                c = slice(c0, c0 + nb)
                Dc = _dense(D[:, c])
                XD = X @ solve(Dc)
                Z[np.ix_(ia, ia[c])] += jj[0]*Dc
                Z[np.ix_(ia, ib[c])] += jm[0]*XD
                Z[np.ix_(ib, ia[c])] += mj[0]*XD
                Z[np.ix_(ib, ib[c])] += mm[0]*Dc
            return
        for rows, (wd, wx), (rd, rx) in ((ia, (jj[1], mj[1]), (ia, ib)), (ib, (mm[1], jm[1]), (ib, ia))):
            if rmap is not None:
                M = -2*(D @ solve(st[rmap[rows]]))             # D Delta (D Sigma) of the stripe columns
                _add(Z, rd, u, wd*M)
                _add(Z, rx, u, wx*(X @ solve(M)))
                continue
            k = np.flatnonzero(np.isin(u, rows))               # stripe rows of this set: unit columns E
            if not len(k):
                continue
            E = np.zeros((len(rows), len(k)), complex)
            E[np.searchsorted(rows, u[k]), np.arange(len(k))] = 1
            M = -2*(D @ solve(E))                              # D Delta (D Sigma) per stripe row
            r = np.r_[rd, rx]
            o = np.argsort(r)
            P, r = np.vstack([wd*M, wx*(X @ solve(M))])[o], _span(r[o])
            nb = min(self.N, max(1, STRIPE//(16*len(P))))
            buf = np.empty((len(P), nb), complex, order='F')
            for c0 in range(0, self.N, nb):
                c1 = min(c0 + nb, self.N)
                np.matmul(P, st[k, c0:c1], out=buf[:, :c1 - c0])
                Z[r, c0:c1] += buf[:, :c1 - c0]

    def _nprhs(self, a, h):
        """Right-hand side parts (J rows, M rows) of _npsheet: h = (<div t, div Delta_i>, <div t, div Sigma_i>)
        of the incident field (exact, _divn)."""
        _, _, solve, X, _, (jj, jm, mj, mm) = self._npops(a)
        De, Dm = h[0][:, None], h[1][:, None]
        return (jj[1]*De + jm[1]*(X @ solve(Dm)))[:, 0], (mj[1]*(X @ solve(De)) + mm[1]*Dm)[:, 0]

    def _bcrows(self, Z=None, b=None):
        """Rows of the rim functions of impedance M sets: their impedance rows only (Gram terms; the PEN half
        of the function is not tested).  Z rows set, or b rows zeroed."""
        rows = sorted({self.nset + n for st in self.sets if st.bc is not None for _, _, n, _ in st.jdof})
        if b is not None:
            b[rows] = 0
            return
        if not rows:
            return
        Z[rows] = 0
        for A in self.sets:
            if A.bc is None:
                continue
            for C, w, q in [(A, 1.0, 0)] + [(self.sets[j], -cj, 1) for j, cj in A.bc]:
                R, K, V, ca, cc = self._triplets(A, C, q)
                on = ca[R] >= self.nset
                np.add.at(Z, (ca[R[on]], cc[K[on]]), w*V[on])

    def _space(self, S):
        """Functions of set S: unknown columns (0-based; junction functions included) and, per slot row,
        their index in that list (-1: none) and sign."""
        a = np.abs(S.dof.astype(np.int64)) - 1
        cols = np.unique(a[a >= 0])
        idx = np.where(a >= 0, np.searchsorted(cols, np.maximum(a, 0)), -1)
        return S.off + cols, idx, np.sign(S.dof)

    def _triplets(self, B, C, q):
        """(row, col, value) of <f_B, T_q f_C> (q of _gmat) over the slot rows of B and C on one triangle
        (local indices into the columns cb, cc of B and C; numpy only, no loop over triangles)."""
        cb, ib, sb = self._space(B)
        cc, ic, sc = self._space(C)
        o = np.argsort(C.tri, kind='stable')
        lo, hi = np.searchsorted(C.tri[o], B.tri, 'left'), np.searchsorted(C.tri[o], B.tri, 'right')
        n = hi - lo                                            # slot rows of C on the triangle of row i of B
        i = np.repeat(np.arange(len(B.tri)), n)
        j = o[np.arange(n.sum()) - np.repeat(np.cumsum(n) - n, n) + np.repeat(lo, n)]
        on = (ib[i] >= 0)[:, :, None] & (ic[j] >= 0)[:, None]
        V = sb[i][:, :, None]*sc[j][:, None]*self._tables(B.tri)[q][B.tri[i]]
        return (np.broadcast_to(ib[i][:, :, None], on.shape)[on], np.broadcast_to(ic[j][:, None], on.shape)[on],
                V[on].astype(complex), cb, cc)

    def _tables(self, tri):
        """Gram tables (3, nt, nbf, nbf) of _gram_tri: (G_t, X_t, D_t) per triangle, computed for tri on
        first use (cached per build)."""
        if self._gt is None:
            self._gt = np.zeros((3, len(self.S.x), self.nbf, self.nbf))
            self._gok = np.zeros(len(self.S.x), bool)
        t = np.unique(tri)
        new = t[~self._gok[t]]
        if len(new):
            self._gt[:, new] = self._gram_tri(new)
            self._gok[new] = True
        return self._gt

    def _gram(self, B):
        """Sparse LU (en.Gram) of the RT Gram G = <f, f> and the mixed Gram X = <f, n x f> of set B (self pairs:
        identity terms of the kernel, one triangle at a time); cached per triangle set."""
        import scipy.sparse as sp
        key = (id(B.tri), id(B.dof))
        if key not in self._grams:
            Gt, Xt, _ = self._gram_tri(B.tri)
            d, s = B.dof, np.sign(B.dof)
            on = (d != 0)[:, :, None] & (d != 0)[:, None]
            sg, a = s[:, :, None]*s[:, None], np.abs(d) - 1
            rows, cols = np.broadcast_to(a[:, :, None], on.shape)[on], np.broadcast_to(a[:, None], on.shape)[on]
            G = sp.csc_matrix(((sg*Gt)[on], (rows, cols)), shape=(B.N, B.N))
            X = sp.csr_matrix(((sg*Xt)[on], (rows, cols)), shape=(B.N, B.N))
            self._grams[key] = (en.Gram(G), X)
        return self._grams[key]

    def _quad(self):
        """Gauss-Legendre rule (p + 8 points per axis) on the collapsed square: points u (nq, 2), weights."""
        s, w = np.polynomial.legendre.leggauss(self.p + 8)
        s, w = (s + 1)/2, w/2
        a, b = np.meshgrid(s, s, indexing='ij')
        return np.stack([a.ravel(), (b*(1 - a)).ravel()], 1), np.outer(w*(1 - s), w).ravel()

    def _gram_tri(self, tri):
        """<f_a, f_b>, <f_a, n x f_b>, <div f_a, div f_b> (len(tri), nbf, nbf) per triangle function.  Piola:
        f dS = J fh du, div f dS = divh fh du; Gauss-Legendre on the collapsed square (curved: exact up to the
        rational 1/|J|, 1e-14 here; flat: exact)."""
        u, wq = self._quad()
        if not self.curved:
            from rt import RT as FRT, physical
            val, jac = FRT(self.p).eval(u)
            V = self.S.x[tri].reshape(-1, 3, 3)
            f, div, _, n, D = physical(V, val, jac, self.nbf, self.p)
            W = wq[None]*D[:, None]
            nf = np.cross(n[:, None, None], f)
        else:
            from basis import RT as CRT
            _, yu, yv = _curved_frame(self.S.x[tri], u)
            nr = np.cross(yu, yv)
            jd = np.linalg.norm(nr, axis=2)
            val, dh = CRT(self.p).eval(u)                              # (nbf, nq, 2), (nbf, nq)
            f = val[None, ..., :1]*yu[:, None] + val[None, ..., 1:]*yv[:, None]   # f dS/du (nt, nbf, nq, 3)
            nf = np.cross((nr/jd[..., None])[:, None], f)
            W = wq[None]/jd
            div = np.broadcast_to(dh[None], (len(tri),) + dh.shape)
        return (np.einsum('tq,taqc,tbqc->tab', W, f, f), np.einsum('tq,taqc,tbqc->tab', W, f, nf),
                np.einsum('tq,taq,tbq->tab', W, div, div))

    def _divn(self, A, src, r):
        """<div f, n.E/ETA0>, <div f, n.H> (2, N_A) of source src in region r over the functions of set A
        (quadrature of _gram_tri)."""
        (u, wq), tri = self._quad(), A.tri
        if not self.curved:
            from rt import RT as FRT, physical
            val, jac = FRT(self.p).eval(u)
            V = self.S.x[tri].reshape(-1, 3, 3)
            _, div, _, n, D = physical(V, val, jac, self.nbf, self.p)
            x = V[:, None, 0] + np.einsum('qi,tic->tqc', u, V[:, 1:] - V[:, None, 0])
            n, W = np.broadcast_to(n[:, None], x.shape), wq[None]*D[:, None]
        else:
            from basis import RT as CRT
            from geometry import monomials
            c, yu, yv = _curved_frame(self.S.x[tri], u)
            x = np.einsum('qm,tmc->tqc', monomials(u, 2), c)
            nr = np.cross(yu, yv)
            n = nr/np.linalg.norm(nr, axis=2)[..., None]
            div = np.broadcast_to(CRT(self.p).eval(u)[1][None], (len(tri), self.nbf, len(u)))
            W = np.broadcast_to(wq[None], (len(tri), len(u)))
        E, H = src.field(self.k[r], self.eta[r], x.reshape(-1, 3))
        en = np.stack([np.einsum('tqc,tqc->tq', n, F.reshape(x.shape)) for F in (E/ETA0, H)])
        loc = np.einsum('tq,taq,ktq->kta', W, div, en)
        out = np.zeros((2, self.N), complex)
        d = A.dof.ravel()
        on = d != 0
        for k in range(2):
            np.add.at(out[k], A.off + np.abs(d[on]) - 1, np.sign(d[on])*loc[k].reshape(-1)[on])
        return out[:, self._space(A)[0]]

    def mproj(self, x, B):
        """Projected twin of set B (N,): sum c G^-1 X x_j (m of an impedance J set; PS film: m of J, J of m)."""
        lu, X = self._gram(B)
        return lu.solve(sum(cj*(X @ x[self.sets[j].off:self.sets[j].off + B.N]) for j, cj in B.zmap))

    def _sub(self, r):
        """Identity surface of the triangles of region r (one unknown per triangle function) and its rows."""
        tri = np.unique(self.slots[r][0])
        x = self.S.x[tri]
        tab = self.S.tab if self.curved else self.S.tab[tri]
        ident = np.arange(1, len(tri)*self.nbf + 1, dtype=np.int32).reshape(-1, self.nbf)
        return en.Surface(x, tab, ident, len(tri)*self.nbf, self.p, self.curved, self.S.fam), tri

    def _tested_field(self, r, fn, n):
        """<f, E>/ETA0, <f, H>, <n x f, E>/ETA0, <n x f, H> (4, ntri, nbf) of the field E, H = fn(pts) on the
        identity surface of region r: Gauss-Legendre, n points per axis on the collapsed square (Piola: f dS =
        J fh du); triangles in chunks of STRIPE bytes."""
        tri = np.unique(self.slots[r][0])
        s, w = np.polynomial.legendre.leggauss(n)
        s, w = (s + 1)/2, w/2
        a, c = np.meshgrid(s, s, indexing='ij')
        u, wq = np.stack([a.ravel(), (c*(1 - a)).ravel()], 1), np.outer(w*(1 - s), w).ravel()
        out = np.zeros((4, len(tri), self.nbf), complex)
        nc = max(1, STRIPE//(len(u)*(96*self.nbf + 96)))
        for t0 in range(0, len(tri), nc):
            tt = tri[t0:t0 + nc]
            if not self.curved:
                from rt import RT as FRT, physical
                val, jac = FRT(self.p).eval(u)
                V = self.S.x[tt].reshape(-1, 3, 3)
                f, _, _, nrm, D = physical(V, val, jac, self.nbf, self.p)
                x = V[:, None, 0] + np.einsum('qi,tic->tqc', u, V[:, 1:] - V[:, None, 0])
                W, nrm = wq[None]*D[:, None], np.broadcast_to(nrm[:, None], x.shape)
            else:
                from basis import RT as CRT
                from geometry import monomials
                cf, yu, yv = _curved_frame(self.S.x[tt], u)
                x = np.einsum('qm,tmc->tqc', monomials(u, 2), cf)
                nr = np.cross(yu, yv)
                nrm = nr/np.linalg.norm(nr, axis=2)[..., None]
                val = CRT(self.p).eval(u)[0]                               # (nbf, nq, 2)
                f = val[None, ..., :1]*yu[:, None] + val[None, ..., 1:]*yv[:, None]   # f dS/du
                W = np.broadcast_to(wq[None], x.shape[:2])
            E, H = (np.asarray(F, complex).reshape(x.shape) for F in fn(x.reshape(-1, 3)))
            nf = np.cross(nrm[:, None], f)
            for i, (g, F, s) in enumerate(((f, E, 1/ETA0), (f, H, 1), (nf, E, 1/ETA0), (nf, H, 1))):
                out[i, t0:t0 + nc] = np.einsum('tq,taqc,tqc->ta', W, g, F)*s
        return out, tri

    def _edge_grad(self, tri, k, r0, n=16):
        """Line-charge part of grad Phi of n x f at point r0, Eq. (edgeq): sum over the edges of each triangle
        of int grad_x g (f . dl), counter-clockwise; (len(tri) nbf, 3).  sinh rule (n points) at the foot of r0
        on the chord of each edge."""
        x, ref = self.S.x[tri], np.array([[0., 0], [1, 0], [0, 1]])
        if self.curved:
            from basis import RT as B
            c, scale = _curved_frame(x, ref[:1])[0], 1.0
        else:
            from rt import RT as B
            V = x.reshape(-1, 3, 3)
            c = np.zeros((len(tri), 6, 3))
            c[:, 0], c[:, 1], c[:, 2] = V[:, 0], V[:, 1] - V[:, 0], V[:, 2] - V[:, 0]
            D = np.linalg.norm(np.cross(c[:, 1], c[:, 2]), axis=1)
            scale = np.repeat(np.sqrt(D)[:, None], self.nbf, axis=1)           # as rt.physical
            scale[:, :3*self.p] = np.repeat(np.linalg.norm(V[:, [2, 0, 1]] - V[:, [1, 2, 0]], axis=2), self.p, axis=1)
            scale = scale.T[:, :, None, None]
        y = lambda u: (c[:, None, 0] + u[..., :1]*c[:, None, 1] + u[..., 1:]*c[:, None, 2] + u[..., :1]**2*c[:, None, 3]
                       + u[..., :1]*u[..., 1:]*c[:, None, 4] + u[..., 1:]**2*c[:, None, 5])
        a, e = ref, ref[[1, 2, 0]] - ref                                       # edge l: a_l + s e_l, s in (0, 1)
        P1, ch = y(a[None]), y((a + e)[None]) - y(a[None])                     # (nt, 3, 3): chord
        L2 = np.einsum('tlc,tlc->tl', ch, ch)
        s0 = np.einsum('tlc,tlc->tl', r0 - P1, ch)/L2                          # foot of r0 on the chord
        h = np.maximum(np.linalg.norm(r0 - P1 - s0[..., None]*ch, axis=2)/np.sqrt(L2), 1e-12)
        g, w = np.polynomial.legendre.leggauss(n)
        a0, a1 = np.arcsinh(-s0/h), np.arcsinh((1 - s0)/h)
        mu = a0[..., None] + (a1 - a0)[..., None]*(g + 1)/2
        s = s0[..., None] + h[..., None]*np.sinh(mu)                           # (nt, 3, n)
        ds = h[..., None]*np.cosh(mu)*(a1 - a0)[..., None]*w/2
        u = (a[None, :, None] + s[..., None]*e[None, :, None]).reshape(len(tri), -1, 2)
        ee = np.repeat(e, n, axis=0)[None]                                     # (1, 3 n, 2)
        yu = c[:, None, 1] + 2*u[..., :1]*c[:, None, 3] + u[..., 1:]*c[:, None, 4]
        yv = c[:, None, 2] + u[..., :1]*c[:, None, 4] + 2*u[..., 1:]*c[:, None, 5]
        val = B(self.p).eval(u.reshape(-1, 2))[0].reshape(self.nbf, len(tri), -1, 2)
        f = (val[..., :1]*yu + val[..., 1:]*yv)/np.linalg.norm(np.cross(yu, yv), axis=2)[..., None]*scale
        fdl = np.einsum('atqc,tqc->atq', f, yu*ee[..., :1] + yv*ee[..., 1:])*ds.reshape(len(tri), -1)
        d = r0 - y(u)
        R = np.linalg.norm(d, axis=2)
        dG = np.exp(1j*k*R)/(4*np.pi*R)*(1j*k - 1/R)/R                         # grad_x g = d dG
        return np.einsum('atq,tq,tqc->tac', fdl, dG, d).reshape(-1, 3)

    def rhs(self, sources, order=0, nthreads=0):
        """Right-hand side (N,) of the sources (Source: PlaneWave, Dipole, Field, Gap, Feed)."""
        if not self._built:
            self.build()
        b = np.zeros(self.N, complex)
        for src in sources:
            if not isinstance(src, Source):
                raise TypeError('source: a Source (PlaneWave, Dipole, Field, Gap, Feed), not %s'
                                % type(src).__name__)
            src._add_rhs(self, b, order, nthreads)
        self._bcrows(b=b)
        return b

    def _incident(self, b, src, order, nthreads):
        """b += rows of the incident field of src in its region: tested fields times the row weights; closed
        Stack sheets: incident E_n, H_n (Eq. npsheet)."""
        r = self._where(src)
        V, tri = src._tested(self, r, order, nthreads)
        pos = {t: i for i, t in enumerate(tri)}
        stri, scls, sdof = self.slots[r]
        w = self.wrhs[r][scls]                                 # (nslot, 4)
        rows = np.einsum('sq,qsa->sa', w, V[:, [pos[t] for t in stri]])
        d, v = sdof.ravel(), rows.ravel()
        m = d != 0
        np.add.at(b, np.abs(d[m]) - 1, np.sign(d[m])*v[m])
        for a, A in enumerate(self.sets):
            if A.nps is not None and any(rr == r for rr, _, _ in A.sides):
                q = self._divn(A, src, r)*2j*self.k[r]*np.array([[ETA0/self.eta[r]], [self.eta[r]/ETA0]])
                ia, ib = self._npops(a)[:2]
                rj, rm = self._nprhs(a, q)
                b[ia] -= rj
                b[ib] -= rm

    def _where(self, src):
        """Region of the incident source src: src.region, or the one region of all its points."""
        if src.region is not None:
            r = src.region
        else:
            rs = np.unique(self.region(src._points()))
            if len(rs) != 1:
                raise ValueError('source points in regions %s: give one region' % rs.tolist())
            r = int(rs[0])
        if not 0 <= r < len(self.k):
            raise ValueError('source region %d: not a region of the model' % r)
        return r

    def region(self, pts, n=4):
        """Region of each point (np,), -1 inside a body with no field.  Winding number w_r of the boundary of
        each region r, its normals out of r (side plus: -, minus: +; a sheet cancels): w_r = 1 in a bounded r,
        0 in an unbounded r (signed volume <= 0) and -1 out of it.  Curved triangles: n x n flat pieces of the
        map.  A point on a surface (in the plane of a piece and inside it, or w not an integer): ValueError."""
        if not self._built:
            self.build()
        X = self.S.x.reshape(self.S.nt, -1, 3)
        if self.curved:
            s = np.arange(n + 1)/n
            I, J = np.meshgrid(np.arange(n + 1), np.arange(n + 1), indexing='ij')
            ok = I + J <= n
            uv = np.stack([s[I[ok]], s[J[ok]]], 1)
            idx = -np.ones((n + 1, n + 1), int)
            idx[I[ok], J[ok]] = np.arange(ok.sum())
            sub = [(idx[i, j], idx[i + 1, j], idx[i, j + 1]) for i in range(n) for j in range(n - i)]
            sub += [(idx[i + 1, j], idx[i + 1, j + 1], idx[i, j + 1]) for i in range(n) for j in range(n - 1 - i)]
            from geometry import monomials
            cf = _curved_frame(self.S.x, uv[:1])[0]
            Y = np.einsum('qm,tmc->tqc', monomials(uv, 2), cf)
            X = Y[:, np.array(sub)].reshape(-1, 3, 3)
            rep = len(sub)
        else:
            X, rep = X[:, :3], 1
        pm = []                                                            # (plus, minus) per triangle
        for S, faces, lab in self.parts:
            fl = np.array([(F.plus, F.minus) for F in faces])
            pm.append(fl[np.zeros(S.nt, int) if lab is None else lab])
        pm = np.concatenate(pm)
        pm = np.repeat(pm, rep, axis=0)
        nreg = len(self.k)
        sgn = np.zeros((len(X), nreg))
        for r in range(nreg):
            sgn[:, r] = (pm[:, 1] == r).astype(float) - (pm[:, 0] == r)
        vol = np.einsum('tc,tc->t', X[:, 0], np.cross(X[:, 1], X[:, 2])) @ sgn/6
        pts = np.atleast_2d(np.asarray(pts, float))
        size = np.ptp(X.reshape(-1, 3), 0).max()
        w = np.zeros((len(pts), nreg))
        nc = max(1, STRIPE//(200*len(X)))
        for p0 in range(0, len(pts), nc):
            a = X[None] - pts[p0:p0 + nc, None, None]                     # (np, nt, 3, 3)
            la = np.linalg.norm(a, axis=3)
            num = np.einsum('ptc,ptc->pt', a[:, :, 0], np.cross(a[:, :, 1], a[:, :, 2]))
            den = (la[..., 0]*la[..., 1]*la[..., 2] + np.einsum('ptc,ptc->pt', a[:, :, 0], a[:, :, 1])*la[..., 2]
                   + np.einsum('ptc,ptc->pt', a[:, :, 1], a[:, :, 2])*la[..., 0]
                   + np.einsum('ptc,ptc->pt', a[:, :, 2], a[:, :, 0])*la[..., 1])
            on = ((np.abs(num) <= 1e-9*la.prod(-1)) & (den <= 0)) | (la.min(-1) <= 1e-9*size)   # in a piece, at a node
            if on.any():
                raise ValueError('region: a point on a surface')
            w[p0:p0 + nc] = 2*np.arctan2(num, den) @ sgn/(4*np.pi)
        if np.abs(w - np.round(w)).max(initial=0) > 1e-6:
            raise ValueError('region: a point on a surface')
        inside = np.round(w) == np.where(vol > 0, 1, 0)
        if (inside.sum(1) > 1).any():
            raise ValueError('region: regions overlap')
        return np.where(inside.any(1), inside.argmax(1), -1)

    def currents(self, x, r):
        """J, M per triangle function (n,) of the currents that radiate in region r, on its identity surface."""
        Sr, tri = self._sub(r)
        pos = {t: i for i, t in enumerate(tri)}
        J, M, mp = np.zeros(Sr.N, complex), np.zeros(Sr.N, complex), {}
        stri, scls, sdof = self.slots[r]
        for i, (t, c) in enumerate(zip(stri, scls)):
            st = self.sets[c]
            sig = [s for rr, s, _ in st.sides if rr == r][0]
            d = sdof[i]
            g, tw = self._twin(st, r)
            v = np.where(d != 0, np.sign(d)*x[np.abs(d) - 1], 0)*sig*g
            o = pos[t]*self.nbf
            if st.kind == 'J':
                J[o:o + self.nbf] += v
            else:
                M[o:o + self.nbf] += ETA0*v
            if tw and sig:
                if c not in mp:
                    mp[c] = self.mproj(x, st)
                w = sig*np.where(d != 0, np.sign(d)*mp[c][np.abs(d) - 1 - st.off], 0)
                if tw == 'J':
                    J[o:o + self.nbf] += w
                else:
                    M[o:o + self.nbf] += ETA0*w
        return Sr, J, M

    def far(self, x, rhat, r=0, order=0, nthreads=0, sources=()):
        """Far field F (nd, 3) in region r of the surface currents and the known currents of the sources (Gap line
        currents): E = F e^{ik r}/r.  Incident fields are not in F."""
        Sr, J, M = self.currents(x, r)
        F = en.far_field(Sr, self.k[r], self.eta[r], J, M, rhat, order, nthreads)
        rhat = np.asarray(rhat, float).reshape(-1, 3)
        for s in sources:
            F = s._add_far(self, r, rhat, F)
        return F

    def _bind(self, g):
        """Cut of gap g: Gauss points x, weights w, line current Mt (nq, 3) = V' t, V', sides; cut[set] =
        (unknowns, flux along nu)."""
        if getattr(g, 'model', None) is self:
            return
        if not self._built:
            self.build()
        t = g.b - g.a
        ln = np.linalg.norm(t)
        t = t/ln
        for f, (S, faces, label) in enumerate(self.parts):
            if g.on is None:
                d = S.P - g.a
                s = d @ t
                on = (np.linalg.norm(d - s[:, None]*t, axis=1) < 1e-9*ln) & (s > -1e-9*ln) & (s < ln*(1 + 1e-9))
            else:
                on = np.asarray(g.on(S.P), bool)
            hit = on[S.T].sum(1) == 2
            if label is not None and hit.any():
                break
        else:
            raise ValueError('gap: no interface mesh line from a to b')
        if not all(faces[i].type in ('PEC', 'GIBC') for i in label[hit]):
            raise ValueError('gap on metal faces')
        g.sides = [(faces[0].plus, 1, 1), (faces[0].minus, -1, -1)]
        xg, wg = np.polynomial.legendre.leggauss(g.ng)
        r = (1 + xg)/2                                         # edge parameter, u -> v
        ref = np.array([[0., 0], [1, 0], [0, 1]])
        cut, x, tan, nrm, g.own = {}, [], [], [], {}           # own: cut points per triangle (cols, u0)

        def own(tt, cols, u0):
            c0, v0 = g.own.get(self.t0[f] + tt, (np.zeros(0, int), np.zeros((0, 2))))
            g.own[self.t0[f] + tt] = (np.concatenate([c0, cols]), np.concatenate([v0, u0]))
        for ti in np.flatnonzero(hit):
            tri = S.T[ti]
            u, v = (int(q) for q in tri[on[tri]])
            if (S.P[v] - S.P[u]) @ t < 0:
                u, v = v, u
            if (min(u, v), max(u, v)) in cut:
                continue
            e = cut[(min(u, v), max(u, v))] = len(cut)
            for tt in np.flatnonzero((S.T == u).any(1) & (S.T == v).any(1)):
                ru, rv = ref[list(S.T[tt]).index(u)], ref[list(S.T[tt]).index(v)]
                own(tt, np.arange(e*g.ng, (e + 1)*g.ng), ru + np.outer(r, rv - ru))
            if S.curved:
                ru, rv = ref[list(tri).index(u)], ref[list(tri).index(v)]
                uv = ru + np.outer(r, rv - ru)
                ts = np.full(g.ng, ti)
                x.append(S.mesh.y(np.array([ti]), uv)[0])
                J1, J2 = S.mesh.tangents(ts, uv)
                tan.append(J1*(rv - ru)[0] + J2*(rv - ru)[1])
                nrm.append(S.mesh.normal(ts, uv))
            else:
                x.append(S.P[u] + np.outer(r, S.P[v] - S.P[u]))
                tan.append(np.tile(S.P[v] - S.P[u], (g.ng, 1)))
                nrm.append(np.tile(S.n[ti], (g.ng, 1)))
        for j, end in enumerate((g.a, g.b) if S.curved else ()):
            iv = int(np.argmin(np.linalg.norm(S.P - end, axis=1)))
            for tt in np.flatnonzero((S.T == iv).any(1)):
                own(tt, np.array([len(cut)*g.ng + j]), ref[[list(S.T[tt]).index(iv)]])
        x, tan, nrm = np.concatenate(x), np.concatenate(tan), np.concatenate(nrm)
        dl = np.linalg.norm(tan, axis=1)
        tan = tan/dl[:, None]
        g.x, g.w = x, dl*np.tile(wg/2, len(cut))
        g.Vp = -g.V*np.sign(np.cross(nrm[0], g.nu) @ tan[0])
        g.Mt = g.Vp*tan
        cen = S.P[S.T].mean(1)
        g.cut = {}
        for c, st in enumerate(self.sets):
            m = np.array([(u, v) in cut for u, v in st.edge[:, :2]], bool) if len(st.edge) else np.zeros(0, bool)
            if m.any():
                tp, tm = st.edge[m, 2] - self.t0[f], st.edge[m, 3] - self.t0[f]
                g.cut[c] = (np.flatnonzero(m), np.sign((cen[tm] - cen[tp]) @ g.nu)*st.flux[m])
        g.model = self

    def _gap_rhs(self, g, order, nthreads):
        """Minus the rows of the gap line current: operator part at the cut points and ends (reciprocity), and
        half the gap field on each side (identity) on the unknowns that cross the cut."""
        if not all(st.nps is None for st in self.sets):
            raise ValueError('gap with a closed Stack sheet (Eq. npsheet) in the model')
        self._bind(g)
        b = np.zeros(self.N, complex)
        G = _Set('M', Face('PEN', g.sides[0][0], g.sides[1][0]), g.sides, None, None, 0, None, None)
        ng = len(g.w)
        Vp = g.Vp
        for r, sg, _ in g.sides:
            Sr, tri = self._sub(r)
            k = self.k[r]
            q = en.point(Sr, k, np.vstack([g.x, g.a, g.b]), order, nthreads)
            loc = {int(t): i for i, t in enumerate(tri)}
            for t, (cols, u0) in g.own.items():                # own points: principal values
                if t not in loc:
                    continue
                rows = slice(loc[t]*self.nbf, (loc[t] + 1)*self.nbf)
                if self.curved:                                # the curved entry is not finite there
                    A, Phi, C = _self_pot(Sr.x[loc[t]], self.p, k, u0)
                    q['A'][rows][:, :, cols], q['Phi'][rows][:, cols], q['C'][rows][:, :, cols] = A, Phi, C
                else:                                          # flat: curl A is normal; no side limit
                    X = Sr.x[loc[t]].reshape(3, 3)
                    n = np.cross(X[1] - X[0], X[2] - X[0])
                    n = n/np.linalg.norm(n)
                    C = q['C'][rows][:, :, cols]
                    q['C'][rows][:, :, cols] = np.einsum('fcq,c,d->fdq', C, n, n)
            Kf = np.einsum('ncp,p,pc->n', q['C'][:, :, :ng], g.w, g.Mt)/ETA0
            Lf = (-1j*k*np.einsum('ncp,p,pc->n', q['A'][:, :, :ng], g.w, g.Mt)
                  + 1j/k*Vp*(q['Phi'][:, ng] - q['Phi'][:, ng + 1]))/ETA0
            pos = np.full(self.S.nt, -1)
            pos[tri] = np.arange(len(tri))
            stri, scls, sdof = self.slots[r]
            cf = np.array([np.zeros(6) if not any(rr == r for rr, _, _ in A.sides) or A.bc is not None
                           or not self._roww(A, r) else
                           (self._scol(A, r, sg, False) if A.ms is None or r == A.ms[0] else np.zeros(6))
                           if A.zsh is not None else self._roww(A, r)*
                           self._pair(A, G, r, [s for rr, s, _ in A.sides if rr == r][0]*sg,
                                      [t for rr, _, t in A.sides if rr == r][0], False) for A in self.sets])
            if cf[:, [NL, NK]].any():
                raise ValueError('gap with n x rows')
            fv = (pos[stri][:, None]*self.nbf + np.arange(self.nbf))
            v = cf[scls, L][:, None]*Lf[fv] + cf[scls, K][:, None]*Kf[fv]
            d = sdof.ravel()
            m = d != 0
            np.add.at(b, np.abs(d[m]) - 1, -np.sign(d[m])*v.ravel()[m])
            for c, (idx, fl) in g.cut.items():
                A = self.sets[c]
                for rr, sa, ta in A.sides:
                    if rr == r:
                        b[A.off + idx] -= 0.5*ta*cf[c, K]*g.V*fl/ETA0
        self._bcrows(b=b)
        return b

    def port(self, g, order=0, nthreads=0):
        """Port g (Gap or Feed) as (b, c): Z x = V b, port current I = c . x, admittance I/V."""
        if not isinstance(g, Port):
            raise TypeError('port: Gap or Feed, not %s' % type(g).__name__)
        b = self.rhs([g], order, nthreads)
        return b/g.V, g._c(self)

    def network(self, ports, Z=None, loads=None, order=0, nthreads=0):
        """Admittance matrix Y (P, P), Y[q, p] = I_q for 1 V at port p and 0 V at the others.  loads[q] (ohm or
        None): lumped impedance Z_L in series with port q, Y_L = (E + Y Z_L)^-1 Y.  Z (default: fill) is
        factored in place and lost: peak memory Z."""
        Z = self.fill(order, nthreads) if Z is None else Z
        bc = [self.port(g, order, nthreads) for g in ports]
        B, C = np.stack([b for b, _ in bc], 1), np.stack([c for _, c in bc])
        Y = C @ en.solve(Z, B)
        if loads is not None and any(loads):
            zl = np.diag([complex(z) if z else 0 for z in loads])
            Y = np.linalg.solve(np.eye(len(Y)) + Y @ zl, Y)
        return Y

    def current(self, x, g, r=None):
        """Port current I = V/Z_in of port g (Gap: total, or of the currents of region r)."""
        return g._c(self, r) @ x

    def _cut(self, g, r=None):
        """Vector v (N,): current through the cut of gap g along nu is v . x (all sides, or those in region r)."""
        self._bind(g)
        v = np.zeros(self.N, complex)
        for c, (idx, fl) in g.cut.items():
            st = self.sets[c]
            if st.kind == 'J':
                v[st.off + idx] += sum(s for rr, s, _ in st.sides if r is None or rr == r)*fl
        return v

    def fields(self, x, pts, r, sources=(), order=0, nthreads=0):
        """E, H (np, 3) in region r at points off the surfaces: surface currents and the sources (incident
        fields of region r, Gap line currents)."""
        Sr, J, M = self.currents(x, r)
        E, H = en.fields(Sr, self.k[r], self.eta[r], J, M, pts, order, nthreads)
        pts = np.atleast_2d(pts)
        for s in sources:
            E, H = s._add_fields(self, r, pts, E, H)
        return E, H


def directions(nth=24, nph=None):
    """Gauss-Legendre x uniform grid: unit vectors (P, 3), weights (P,) summing to 4 pi."""
    nph = nph or 2*nth
    x, w = np.polynomial.legendre.leggauss(nth)
    T, P = np.meshgrid(np.arccos(x), 2*np.pi*np.arange(nph)/nph, indexing='ij')
    W = np.repeat(w, nph)*2*np.pi/nph
    T, P = T.ravel(), P.ravel()
    return np.stack([np.sin(T)*np.cos(P), np.sin(T)*np.sin(P), np.cos(T)], 1), W


def _green(pts, y, k):
    """d = pts - y (np, ny, 3), G, G'/R (grad G = d G'/R)."""
    d = pts[:, None] - y[None]
    R = np.linalg.norm(d, axis=2)
    G = np.exp(1j*k*R)/(4*np.pi*R)
    return d, G, G*(1j*k - 1/R)/R


def _self_pot(x, p, k, u0, n=16):
    """A (nbf, 3, m), Phi (nbf, m), C = curl A (nbf, 3, m) of the RT(p) functions of the curved triangle with
    nodes x (18,) at its own points y(u0), u0 (m, 2) on the closure: Piola (f dS = J fh du, div f dS = divh
    du), Duffy rules on the sub-triangles at u0 (sinh rule along the far edge).  The curved point entry is
    not finite there."""
    from basis import RT as CRT
    from geometry import NODES6, monomials
    c = np.linalg.solve(monomials(NODES6, 2), x.reshape(6, 3))
    ref = np.array([[0., 0], [1, 0], [0, 1]])
    s, w = np.polynomial.legendre.leggauss(n)
    s, w = (s + 1)/2, w/2
    rt = CRT(p)
    A, Phi, C = (np.zeros((rt.nbf, 3, len(u0)), complex), np.zeros((rt.nbf, len(u0)), complex),
                 np.zeros((rt.nbf, 3, len(u0)), complex))
    for i, v in enumerate(u0):
        xo = monomials(v, 2) @ c
        for l in range(3):
            r1, r2 = ref[l], ref[(l + 1) % 3]
            e = r2 - r1
            L2 = e @ e
            h = abs((r1 - v)[0]*e[1] - (r1 - v)[1]*e[0])/np.sqrt(L2)      # distance to the far edge
            if h < 1e-12:
                continue
            e0 = (v - r1) @ e/L2                                           # foot on the far edge
            a0, a1 = np.arcsinh(-e0*np.sqrt(L2)/h), np.arcsinh((1 - e0)*np.sqrt(L2)/h)
            mu = a0 + (a1 - a0)*s                                          # sinh rule along the edge
            eta = e0 + h/np.sqrt(L2)*np.sinh(mu)
            deta = (a1 - a0)*w*h/np.sqrt(L2)*np.cosh(mu)
            q = r1 + np.outer(eta, e)
            u = (v + s[None, :, None]*(q - v)[:, None]).reshape(-1, 2)         # Duffy at v
            ww = (np.outer(deta, w*s)*h*np.sqrt(L2)).ravel()
            y = monomials(u, 2) @ c
            J1 = c[1] + 2*np.outer(u[:, 0], c[3]) + np.outer(u[:, 1], c[4])
            J2 = c[2] + np.outer(u[:, 0], c[4]) + 2*np.outer(u[:, 1], c[5])
            d = xo - y
            R = np.linalg.norm(d, axis=1)
            G = np.exp(1j*k*R)/(4*np.pi*R)*ww
            dG = G*(1j*k - 1/R)/R                              # grad_x G = d dG
            val, div = rt.eval(u)
            f = val[..., :1]*J1 + val[..., 1:]*J2               # (nbf, nq, 3)
            A[:, :, i] += np.einsum('q,aqc->ac', G, f)
            Phi[:, i] += div @ G
            C[:, :, i] += np.einsum('q,qc,aqc->ac', dG, d[:, [1, 2, 0]], f[..., [2, 0, 1]]) - \
                np.einsum('q,qc,aqc->ac', dG, d[:, [2, 0, 1]], f[..., [1, 2, 0]])
    return A, Phi, C


ROWS = {'field': Model._rows_field, 'gram': Model._rows_gram, 'sheet': Model._rows_sheet}   # row kind -> rows
