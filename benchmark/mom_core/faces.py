"""Faces and their current sets.  Face: type, side regions, ie, law; FORMS: (type, law, placement, ie) -> builder."""
import itertools

import numpy as np

import engine as en
from media import Stack
from sheets import _closed, _gstc, _sheetform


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
    def both(self):
        """Sides of a current shared by both regions: sigma, tau = 1 (plus), -1 (minus)."""
        return [(self.plus, 1, 1), (self.minus, -1, -1)]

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


class _Set:
    """One current set: kind 'J' or 'M'; face: its row control; sides [(region, sigma, tau)]; slot rows on
    triangles tri with signed local unknowns dof; N unknowns (off + 1 .. off + N); edge (u, v, t+, t-: global
    triangles) and flux of its edge unknowns."""

    def __init__(self, kind, face, sides, tri, dof, N, edge, flux):
        self.kind, self.face, self.sides, self.tri, self.dof = kind, face, sides, tri, dof
        self.N, self.edge, self.flux, self.off = N, edge, flux, 0
        self.own = None if tri is None else np.unique(tri)   # triangles of the set (also those without unknowns)
        self.zmap, self.zsh = (), None  # impedance J sets: m = sum c n x J_j over (j, c); open sheet Z/ETA0 (2 x 2)
        self.proj = False               # m by RT projection G^-1 X (CFIE, MFIE rows)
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

    def side(self, r):
        """(sigma, tau) of the set in region r; None: no side there."""
        return next(((s, t) for rr, s, t in self.sides if rr == r), None)

    def sigma(self, r):
        """Sign sigma of the set in region r; 0: no field in r."""
        return (self.side(r) or (0,))[0]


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


class Forms:
    """Set builders of Model, one per entry of FORMS."""

    def _interface_rows(self, faces, label):
        """Checked interface: regions a, b, face type per triangle, row controls of the side and mean sets, GIBC
        faces in use."""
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
        return a, b, kind, row, mrow, imp

    def _impedance_m(self, out, at, n0, bc, face, T, Z, deembed):
        """Impedance M sets of an interface (sets out, indices at from n0, metal triangles T; Z: two-port, None:
        opaque): Gram rows bc; closed Stack: normal polarisation, Eq. (npol): no rim."""
        side = [(at['j' + k], at['m' + k], int(k) - 1) for k in '12' if 'm' + k in at]
        js = (at.get('j1'), at.get('j2'))
        for j, m, s_ in side:
            out[m - n0].bc = tuple((js[i], c) for i, c in enumerate(bc[s_]) if c != 0)
            out[m - n0].rows = 'gram'
            out[j - n0].mown = m
        z = face.law
        if not (isinstance(z, Stack) and _closed(T)):
            return
        de = deembed if z.deembed is None else z.deembed
        e, h = z.npol(self.k0, self.media[face.minus] if de and not face.opaque else None)
        if face.opaque:
            for j, m, s_ in side:
                out[m - n0].npe = ((j, e[0, 0] if s_ == 0 else -e[0, 0]),)
        else:                                          # row s: delta E_s; J_s - n x delta H_s in both rows
            jj, mm = (at['j1'], at['j2']), (at['m1'], at['m2'])
            for s_, sg in ((0, -1), (1, 1)):
                out[mm[s_] - n0].npe = tuple(zip(jj, e[s_]))
                out[mm[s_] - n0].npm = tuple(zip(mm, sg*(Z[s_] @ h)))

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
        a, b, kind, row, mrow, imp = self._interface_rows(faces, label)
        if imp and not imp[0].opaque:
            Z = self._zmat(imp[0], deembed)
            if _sheetform(Z):
                return self._film(S, t0, kind, imp[0], deembed)
        metal = np.isin(kind, ('PEC', 'GIBC'))
        mean = faces[0].both
        if imp and not imp[0].opaque:                          # J1 also in b, J2 also in a: columns only
            s1, s2 = [(a, 1, 1), (b, 0, 1)], [(b, 1, -1), (a, 0, -1)]
        else:
            s1, s2 = [(a, 1, 1)], [(b, 1, -1)]
        out, n0, bc = [], len(self.sets), None
        if imp:                                                # rows <t, M_s> = sum_j c_sj <t, n x J_j>, Eq. (ifimp)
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
            self._impedance_m(out, at, n0, bc, imp[0], S.T[metal], None if imp[0].opaque else Z, deembed)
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
        mean, sh = face.both, [(a, 0.5, 1), (b, 0.5, -1)]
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
        return self._sets(S, face, t0, [('J', face.both), ('M', face.both)])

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
        n0 = len(self.sets)
        new = self._sets(S, Face('PEN', face.plus, face.minus, 'PS'), t0, [('J', face.both), ('M', face.both)],
                         [((n0, B),), ((n0 + 1, -C),)])
        new[0].ps, new[1].ps = (face.minus, A), (face.minus, D)
        return new
