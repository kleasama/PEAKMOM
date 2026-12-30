"""Faces and their current sets.  Face: type, side regions, ie, law; FORMS: (type, law, placement, ie) -> builder."""
import itertools
import warnings

import numpy as np

import engine as en
from media import Stack
from sheets import _closed, _gstc, _sheetform


IES = {'PEN': ('PMCHWT', 'PS', 'CPS'), 'PEC': ('EFIE', 'MFIE', 'CFIE'), 'PMC': ('EFIE', 'MFIE', 'CFIE'),
       'GIBC': ('EFIE', 'MFIE', 'CFIE', 'PS')}     # integral equations per face type; first: default.  Row weights of
                                                   # the ie of PEC, PMC, GIBC and CPS: Model._weights
METAL = ('PEC', 'GIBC')                            # types with side currents J in an interface


class Face:
    """Face type, side regions (normal to plus; -1: no field), integral equation ie (None: first of IES),
    CFIE, CPS weight alpha in [0, 1], GIBC law: Zs (ohm, opaque), 2 x 2 Z (ohm, two-port) or Stack.
    Resistive sheet R: law=R*np.ones((2, 2)); a scalar R is the opaque Zs."""

    def __init__(self, type, plus=0, minus=-1, ie=None, alpha=0.5, law=None):
        if type not in IES:
            raise ValueError('face type %s: one of %s' % (type, ', '.join(IES)))
        ie = ie or IES[type][0]
        if ie not in IES[type]:
            raise ValueError('%s: ie %s, not one of %s' % (type, ie, ', '.join(IES[type])))
        if (law is not None) != (type == 'GIBC'):
            raise ValueError('GIBC needs a law' if law is None else '%s takes no law: GIBC only' % type)
        if np.iscomplexobj(alpha) or not 0 <= alpha <= 1:
            raise ValueError('alpha: real, 0 to 1')
        if not (law is None or isinstance(law, Stack) or np.shape(law) in ((), (2, 2)) and np.isfinite(law).all()):
            raise ValueError('law: a finite number, 2 x 2 matrix or Stack')
        if not all(isinstance(r, (int, np.integer)) and r >= -1 for r in (plus, minus)):
            raise ValueError('regions plus, minus: integers, -1 for no field')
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


FORMS = {}            # (type, law kind, placement, ie) -> Model method (S, face, tri): current sets of one face


def _form(types, laws, places, ies):
    """Register a builder for the product of the keys."""
    def reg(fn):
        FORMS.update({k: fn for k in itertools.product(types, laws, places, ies)})
        return fn
    return reg


def _mkey(F):
    """Metal key of a face: (type, law) for PEC, GIBC; None for PEN, PMC."""
    if F.type not in METAL:
        return None
    z, num = F.law, lambda v: tuple(map(complex, v))
    if isinstance(z, Stack):
        return F.type, tuple(map(num, z.layers)), z.back if z.back in (None, 'PEC') else num(z.back), z.deembed
    return F.type, z if z is None else (np.shape(z), num(np.ravel(z)))


def _groups(faces, label):
    """Labels per interface call: one face type per triangle, several metal types per interface.  The first
    call takes the PEN and PMC triangles and the first metal key, each further call one more metal key; the
    other triangles get -1 (none).  The edges between the calls are junctions (_junctions)."""
    keys = list(dict.fromkeys(k for k in map(_mkey, faces) if k is not None)) or [None]
    for g, key in enumerate(keys):
        take = [(_mkey(F) == key) if _mkey(F) is not None else g == 0 for F in faces]
        yield np.where(np.asarray(take)[label], label, -1)


class _Set:
    """One current set: kind 'J' or 'M'; sides [(region, sigma, tau)]; slot rows on triangles tri with signed local
    unknowns dof; N unknowns (off + 1 .. off + N); edge (u, v, t+, t-: points and triangles of the model) and flux
    of its edge unknowns; own: its triangles, also those without unknowns (None: those of tri).
    face: its row control, not always the face of the user; its type selects the rows (PEN: sum over both sides)."""

    def __init__(self, kind, face, sides, tri, dof, N, edge, flux, own=None):
        self.kind, self.face, self.sides, self.tri, self.dof = kind, face, sides, tri, dof
        self.N, self.edge, self.flux, self.off = N, edge, flux, 0
        self.own = np.unique(tri) if own is None and tri is not None else own
        self.rows = 'field'             # coefficient rows (ROWS): 'field', 'gram' (bc) or 'sheet' (zsh)
        # projected m (CFIE, MFIE rows; PS film)
        self.zmap = ()                  # m = sum c n x J_j over (j, c)
        self.proj = False               # m by RT projection G^-1 X
        self.ps = None                  # PS film: (region b, Gamma scalar); zmap: its n x part (_f_ps)
        # impedance M set (RT unknowns) and its J set
        self.bc = None                  # M: rows <t, M> = sum c <t, n x J_j> over (j, c)
        self.npe, self.npm = (), ()     # M rows: normal polarisation, Eq. (npol): (set, coefficient)
        self.mown = None                # J: index of its own-side M set (E_t = tau n x M)
        # GIBC sheet
        self.zsh = None                 # its chain (Sheets._chain)
        self.ms = None                  # film in an interface (_film): (a, mean J, mean M)
        self.nps = None                 # closed open-form Stack, J set: Stack.npol weights (e, h)
        self.ops, self.divn = None, None    # J set: its operators (_npops) and quadrature tables (_divn)
        # junctions
        self.jdof, self.jtaken = [], set()  # junction functions (row, slot, n, sign), taken (row, slot) (_jslot)
        self.seam, self.base = {}, None     # seam sets by row weights (_seam); seam set: its set
        self.roww = None                # seam set: weights of its field rows {region: w} (_jrows)
        # PS, CPS rows
        self.mix = ()                   # regions with both rows, E and H at 1/2 (_psmix)
        self.outer = 1                  # CPS: side of its combined J row (_cps_side)

    def side(self, r):
        """(sigma, tau) of the set in region r; None: no side there."""
        return next(((s, t) for rr, s, t in self.sides if rr == r), None)

    def sigma(self, r):
        """Sign sigma of the set in region r; 0: no field in r."""
        return (self.side(r) or (0,))[0]


def _subset(kind, face, sides, S, idx, gt):
    """_Set on triangles idx of surface S (gt: their numbers in the model); no slot without unknowns."""
    dof, N, (xt, xd), edge, flux = en.unknowns(S.T[idx], S.P, S.p, S.curved)
    edge = np.concatenate([edge[:, :2], gt[idx[edge[:, 2:]]]], 1)
    tri = gt[idx[np.concatenate([np.arange(len(idx)), xt]).astype(int)]]
    dof = np.concatenate([dof, xd]).astype(np.int32)
    use = (dof != 0).any(1)
    return _Set(kind, face, sides, tri[use], dof[use], N, edge, flux, gt[idx])


class Forms:
    """Set builders of Model, one per entry of FORMS.  Needs: sets (numbers of the new sets), k0, media; Sheets._chain,
    _zmat, _impedance, _gamma.  Gives: the current sets (_Set) of a face or an interface."""

    def _interface_rows(self, faces, label):
        """Checked interface: regions a, b, face type per triangle, row controls of the side and mean sets, GIBC
        faces in use (one metal key per call, _groups)."""
        a, b = faces[0].plus, faces[0].minus
        if a == b:
            raise ValueError('an interface needs two regions')
        if min(a, b) < 0 and not faces[0].opaque:
            raise ValueError('interface with one region: opaque GIBC faces only')
        if any((F.plus, F.minus) != (a, b) for F in faces):
            raise ValueError('interface: all faces need the same plus and minus regions')
        if any(F.type != 'PEN' and F.ie != 'EFIE' for F in faces):
            raise ValueError('interface: PEC, PMC and GIBC faces take EFIE rows only')
        kind = np.array([F.type for F in faces] + ['none'])[label]           # label -1: none (_groups)
        row = Face('PEN', a, b) if min(a, b) >= 0 else Face('PEC', a, b)
        pen = {(F.ie, F.alpha if F.ie == 'CPS' else 0) for F in faces if F.type == 'PEN'} or {('PMCHWT', 0)}
        if len(pen) > 1:
            raise ValueError('one PEN ie per interface')
        mrow = Face('PEN', a, b, *pen.pop()) if min(a, b) >= 0 else row      # rows of the mean sets
        imp = [faces[i] for i in np.unique(label) if i >= 0 and faces[i].type == 'GIBC']
        return a, b, kind, row, mrow, imp

    def _impedance_m(self, out, at, n0, bc, face, T, Z, deembed):
        """Impedance M sets of an interface (sets out, indices at from n0, metal triangles T, Z/ETA0; opaque:
        diagonal): Gram rows bc; closed Stack: normal polarisation, Eq. (npol): no rim."""
        js, ms = [at.get('j1'), at.get('j2')], [at.get('m1'), at.get('m2')]
        pick = lambda sets, c: tuple((j, v) for j, v in zip(sets, c) if v != 0)
        for s, (j, m) in enumerate(zip(js, ms)):
            if m is not None:
                out[m - n0].bc, out[m - n0].rows, out[j - n0].mown = pick(js, bc[s]), 'gram', m
        z = face.law
        if not (isinstance(z, Stack) and _closed(T)):
            return
        de = deembed if z.deembed is None else z.deembed
        e, h = z.npol(self.k0, self.media[face.minus] if de and not face.opaque else None)
        for s, m in enumerate(ms):                     # row s: delta E_s; J_s - n x delta H_s in both rows
            if m is not None:
                out[m - n0].npe, out[m - n0].npm = pick(js, e[s]), pick(ms, (2*s - 1)*(Z[s] @ h))

    def _interface(self, S, faces, label, gt, deembed=False):
        """Sets of one interface between regions a (plus) and b, partly covered by metal (PEC or GIBC) or PMC
        faces (system T, classic composite form): mean J and M (sigma 1, -1) on the PEN triangles; side
        currents J1, J2 on metal and M1, M2 on PMC (sigma 1 in one region).  Rim edges are junctions (_junctions).
        PEN ie PS, CPS: one-region rows on the mean sets; half the PMCHWT rows if a rim touches metal (_psmix).
        Opaque GIBC: RT M1, M2 per side too, rows <t, M_s> = sum c <t, n x J_j> (Eq. ifimp; rim M is a junction
        function tested by these rows); two-port GIBC: the same with c_sj from both J (shielding, J1 also in b
        and J2 in a with sigma 0), or _film if _sheetform(Z).  Rows: E1 + E2 and H1 + H2 on the mean sets, EFIE1,
        EFIE2 (dual: HFIE1, HFIE2) on the side sets.  An EFIE GIBC face is one all-metal interface (deembed
        True; opaque: one side may be -1, no set there)."""
        a, b, kind, row, mrow, imp = self._interface_rows(faces, label)
        if imp and not imp[0].opaque:
            h = self._chain(imp[0], deembed)
            if _sheetform(h):
                return self._film(S, gt, kind, imp[0], h, deembed)
        metal = np.isin(kind, METAL)
        mean = faces[0].both
        if imp and not imp[0].opaque:                          # J1 also in b, J2 also in a: columns only
            s1, s2 = [(a, 1, 1), (b, 0, 1)], [(b, 1, -1), (a, 0, -1)]
        else:
            s1, s2 = [(a, 1, 1)], [(b, 1, -1)]
        out, n0, bc = [], len(self.sets), None
        if imp:                                                # rows <t, M_s> = sum_j c_sj <t, n x J_j>, Eq. (ifimp)
            Z = self._zmat(imp[0], deembed)                    # opaque: diagonal; shielding form: M_s maps both J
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
            out.append(_subset(kd, mrow if sides is mean else row, sides, S, idx, gt))
        if isimp.any():
            self._impedance_m(out, at, n0, bc, imp[0], S.T[metal], Z, deembed)
        return out

    def _film(self, S, gt, kind, face, h, deembed):
        """Mean + sheet form of a GIBC film (chain h) in an interface (Eq. msheet): mean J, M (sigma 1, -1) on the PEN
        and film triangles, PMCHWT rows with the jump terms of the sheet; sheet J_s, M_s (sigma 1/2 in both regions)
        on the film, GSTC rows on side a (_rows_sheet).  No rim unknowns of J_s, M_s (free sheet edge, also at
        junctions); M_s only if the sheet has two currents (_gstc).  PMC triangles keep their side sets."""
        a, b = face.plus, face.minus
        z = face.law
        de = deembed if not isinstance(z, Stack) or z.deembed is None else z.deembed
        film, two, n0 = kind == 'GIBC', _gstc(h)[0], len(self.sets)
        mean, sh = face.both, [(a, 0.5, 1), (b, 0.5, -1)]
        out = []
        dm = np.isin(kind, ('PEN', 'GIBC'))
        for kd, sel, sides in (('J', dm, mean), ('M', dm, mean), ('J', film, sh),
                               ('M', film & two, sh),
                               ('M', kind == 'PMC', [(a, 1, 1)]), ('M', kind == 'PMC', [(b, 1, -1)])):
            idx = np.flatnonzero(sel)
            if not len(idx):
                continue
            out.append(_subset(kd, Face('PEN', a, b), sides, S, idx, gt))
        J = out[2]
        J.zsh, J.ms, J.rows = h, (a, n0, n0 + 1), 'sheet'
        if two:
            out[3].zsh, out[3].ms, out[3].rows = h, J.ms, 'sheet'
        if isinstance(z, Stack) and two and _closed(S.T[film]):  # normal polarisation, Eq. (npsheet): no rim
            J.nps = z.npol(self.k0, self.media[b] if de else None)
        return out

    def _sets(self, S, face, gt, kinds, zmaps=((),), zsh=None):
        """Sets (kind, sides) of face on all triangles of S; zmaps, zsh: _impedance."""
        xt, xd = S.extra
        tri, dof = np.concatenate([gt, gt[xt]]), np.concatenate([S.dof, xd])
        edge = np.concatenate([S.edge[:, :2], gt[S.edge[:, 2:]]], 1)
        new = [_Set(kd, face, sides, tri, dof, S.N, edge, S.flux) for kd, sides in kinds]
        for st, zm in zip(new, list(zmaps)*len(new)):
            st.zmap, st.zsh, st.proj = zm, zsh, bool(zm)        # CFIE/MFIE faces: m by RT projection
            st.rows = 'field' if zsh is None else 'sheet'
        return new

    @_form(['PEN'], [None], ['wall'], ['PMCHWT', 'PS', 'CPS'])
    def _f_pen(self, S, face, gt):
        """J and M shared by the sides (PS, CPS: the same mean sets, rows of one region each, _rows_field)."""
        return self._sets(S, face, gt, [('J', face.both), ('M', face.both)])

    @_form(['PEC', 'PMC'], [None], ['side', 'wall'], ['EFIE', 'MFIE', 'CFIE'])
    @_form(['PEC', 'PMC'], [None], ['sheet'], ['EFIE'])
    def _f_wall(self, S, face, gt):
        """PEC: J (PMC: M) per side in field; sheet: one."""
        kd = 'J' if face.type == 'PEC' else 'M'
        if face.place == 'sheet':
            return self._sets(S, face, gt, [(kd, [(face.plus, 1, 1)])])
        return self._sets(S, face, gt, [(kd, [(r, 1, tau)]) for r, tau in ((face.plus, 1), (face.minus, -1))
                                        if r >= 0])

    @_form(['GIBC'], ['opaque'], ['side', 'wall'], ['EFIE'])
    @_form(['GIBC'], ['twoport'], ['wall'], ['EFIE'])
    def _f_metal(self, S, face, gt):
        """EFIE GIBC: one all-metal interface (_interface: side M and Gram rows, or mean + sheet)."""
        return self._interface(S, [face], np.zeros(S.nt, int), gt, True)

    @_form(['GIBC'], ['opaque'], ['side'], ['MFIE', 'CFIE'])
    @_form(['GIBC'], ['twoport'], ['wall'], ['MFIE', 'CFIE'])
    @_form(['GIBC'], ['opaque', 'twoport'], ['sheet'], ['EFIE'])
    def _f_map(self, S, face, gt):
        """GIBC by J with projected m (MFIE, CFIE), or open sheet (GSTC rows)."""
        kinds, zmaps, zsh = self._impedance(face, len(self.sets))
        new = self._sets(S, face, gt, kinds, zmaps, zsh)
        z = face.law
        if zsh is None:
            self._tl_only(face, S)
        elif isinstance(z, Stack) and z.layers and len(new) == 2 and _closed(S.T):
            new[0].nps = z.npol(self.k0, None if face.opaque or z.deembed is False else self.media[face.minus])
        return new

    @staticmethod
    def _tl_only(face, S):
        """Warning: the MFIE, CFIE and PS forms of a closed Stack have no normal-polarisation term."""
        if isinstance(face.law, Stack) and face.law.layers and _closed(S.T):
            warnings.warn('GIBC %s: closed Stack without its normal-polarisation term; EFIE has it' % face.ie)

    @_form(['GIBC'], ['twoport'], ['wall'], ['PS'])
    def _f_ps(self, S, face, gt):
        """Two-port film, PS: J_a, M_a with the PEN PS rows (E_a, H_b).  Side b by the law, x_b = -Gamma x_a
        (q = 0: no source in the film), Gamma = ABCD of the film: J_b = -(A J_a - C n x M_a), M_b = -(D M_a +
        B n x J_a).  A, D scale the region-b columns; the n x parts are projected twins (zmap, Eq. ibcP)."""
        (A, B), (C, D) = self._gamma(face)
        self._tl_only(face, S)
        n0 = len(self.sets)
        new = self._sets(S, Face('PEN', face.plus, face.minus, 'PS'), gt, [('J', face.both), ('M', face.both)],
                         [((n0, B),), ((n0 + 1, -C),)])
        new[0].ps, new[1].ps = (face.minus, A), (face.minus, D)
        return new
