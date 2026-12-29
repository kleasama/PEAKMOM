"""Frozen orders of the prototype, coarser than the library (pm_corders.f90; handbook tab:cv-ftouch, tab:cv-nord,
tab:cv-ffar).  No order changes at run time.

kd = |k| times the larger diameter; r = gap / larger diameter; p = basis degree.  Validated for kd <= 16."""
FAR_RATIO = 0.25                                  # near: no shared vertex and r < FAR_RATIO (as planar)
TOUCH = dict(self=10, edge=12, vertex=10)         # points per dimension at p = 1; + (p - 1)
VERTEX_PHASE = 14                                 # vertex pairs, kd > 4
NEAR_Q = (2, 1)                                   # extraction level of g and of grad g
NEAR_OUTER = 12                                   # base order of the sinh outer rule
NEAR_REM = ((4, 12), (16, 14))                    # (kd up to, remainder points per dimension)
FAR_R = (0.35, 0.5, 1.0, 1.5, 3.0)                # band edges in r
FAR_KD = (1, 4, 16)                               # band edges in kd
FAR_N = ((12, 12, 12), (10, 10, 12), (8, 8, 10), (6, 6, 10), (5, 6, 10), (4, 6, 10))   # [r band][kd band]; + (p - 1)


def band(x, edges):
    return sum(x >= e for e in edges)


def frozen(cls, kd, r, p):
    """Orders of one pair: class self, edge, vertex, near or far."""
    if cls in TOUCH:
        n = (VERTEX_PHASE if cls == 'vertex' and kd > 4 else TOUCH[cls]) + p - 1
        return dict(touch=(n, n, n))
    if cls == 'near':
        rem = next((n for top, n in NEAR_REM if kd <= top), NEAR_REM[-1][1])
        return dict(Q=NEAR_Q, outer=NEAR_OUTER, rem=(rem, rem))
    return dict(far=FAR_N[band(r, FAR_R)][min(band(kd, FAR_KD[:-1]), 2)] + p - 1)
