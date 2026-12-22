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
from core import Model, directions
from faces import FORMS, IES, Face
from media import ETA0, Stack, medium
from ports import Feed, Gap, Port, sparams
from sources import Dipole, Field, PlaneWave, Source, frame

__all__ = ['ETA0', 'FORMS', 'IES', 'Dipole', 'Face', 'Feed', 'Field', 'Gap', 'Model', 'PlaneWave', 'Port', 'Source',
           'Stack', 'directions', 'frame', 'medium', 'sparams']
