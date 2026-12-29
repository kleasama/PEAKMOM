! Curved pairs and points: classes, frozen orders, fast preset.  Handbook tab:cv-classes,
! sec:cv-orders.
!   Class:       pm_cclassify
!   Far:         pm_cfar_pair, pm_cfar_degree, pm_cfast_far
!   Touching:    pm_ctouch_order, low_case, pm_cfast_touch
!   Near, point: pm_cnear_order, pm_cpoint_order
!   Shape:       shape_q, sagitta_q, shift_q of one triangle; edge_extent, pair_angle,
!                local_wedge, ratio_h of a touching pair

module pm_corders
! Constants
  use pm_kinds, only: dp
! Interfaces
  use pm_quadrature, only: pm_gauss_max_n
  use pm_geom, only: cross3
  use pm_orders, only: far_ratio, far_sphere
  use pm_cnear, only: pm_cnear_tri_dist
  use pm_cmap, only: pm_cfamily, pm_cpoint, local_orders

  implicit none

! Private by default.
  private

! Public entities.
! Classes
  public :: pm_cclassify
  public :: pm_ckind_far, pm_ckind_vertex, pm_ckind_edge, pm_ckind_self, pm_ckind_near
! Orders
  public :: pm_cfar_pair, pm_cfar_degree, pm_cfast_far
  public :: pm_ctouch_order, pm_cfast_touch
  public :: pm_cnear_order, pm_cpoint_order
  public :: kd_max, fast_kd, near_far, near_farn, point_ratio, pw_rot
! Shape of a vertex pair
  public :: ratio_h

! Constant definitions
! Pair classes; 1, 2, 3 = shared vertices.
  integer, parameter :: pm_ckind_far = 0
  integer, parameter :: pm_ckind_vertex = 1
  integer, parameter :: pm_ckind_edge = 2
  integer, parameter :: pm_ckind_self = 3
  integer, parameter :: pm_ckind_near = 4
! Frozen orders: kd = |k| (larger chord diameter) <= kd_max (16, rounded up).
  real(dp), parameter :: kd_max = 16*(1 + 1.0e-12_dp)
! Near: no shared vertex, gap / larger diameter < far_ratio; gap sampled (sg + 1 per
! edge) if the bounding-sphere gap ratio is below far_sphere (both of pm_orders).
  integer, parameter :: sg = 4
! Sampled gap below gap_refine: gap_rounds rounds of projections to the closed triangles.
  real(dp), parameter :: gap_refine = 0.4_dp
  integer, parameter :: gap_rounds = 2
! Far rule degree far_d (kd band, r band, p, rotated); bands kd <= far_kd, r < far_r.
! Rows as tab:cv-ffar: one kd band, columns r bands; plain p = 1 .. 3, then rotated.
  real(dp), parameter :: far_r(6) = [0.3_dp, 0.35_dp, 0.5_dp, 1.0_dp, 1.5_dp, 3.0_dp]
  real(dp), parameter :: far_kd(5) = [1.0_dp, 2.0_dp, 4.0_dp, 8.0_dp, 12.0_dp]
  integer, parameter :: far_d(6, 7, 3, 0:1) = reshape([ &
       26, 24, 22, 17, 12, 10, 10, &
       26, 24, 22, 17, 12, 12, 10, &
       26, 22, 20, 17, 14, 12, 12, &
       26, 22, 20, 17, 17, 14, 14, &
       26, 22, 20, 18, 18, 18, 18, &
       26, 24, 24, 22, 22, 22, 22, &
       26, 24, 24, 18, 14, 12, 12, &
       26, 24, 24, 17, 14, 12, 12, &
       26, 24, 22, 17, 14, 13, 13, &
       26, 24, 22, 18, 17, 17, 17, &
       26, 24, 22, 20, 20, 20, 20, &
       26, 24, 24, 24, 24, 24, 24, &
       32, 28, 28, 22, 17, 14, 12, &
       32, 28, 28, 22, 17, 14, 14, &
       32, 28, 28, 20, 17, 14, 14, &
       32, 26, 24, 20, 18, 18, 18, &
       32, 26, 24, 22, 22, 22, 22, &
       32, 26, 24, 24, 24, 24, 24, &
       26, 24, 20, 14, 14, 14, 14, &
       24, 22, 20, 14, 14, 14, 14, &
       24, 22, 20, 14, 13, 13, 12, &
       24, 22, 18, 17, 17, 17, 17, &
       26, 22, 20, 20, 20, 20, 18, &
       26, 24, 22, 22, 22, 22, 22, &
       26, 24, 20, 17, 14, 14, 14, &
       26, 24, 20, 14, 14, 14, 14, &
       24, 22, 20, 14, 14, 14, 14, &
       24, 22, 20, 17, 17, 17, 17, &
       24, 24, 20, 20, 20, 20, 18, &
       26, 24, 24, 24, 24, 24, 22, &
       32, 26, 26, 20, 14, 14, 14, &
       32, 26, 26, 18, 14, 14, 14, &
       30, 26, 26, 18, 17, 17, 14, &
       28, 26, 24, 18, 17, 17, 17, &
       26, 26, 22, 22, 22, 22, 20, &
       26, 26, 24, 24, 24, 24, 22], &
       [6, 7, 3, 2], order=[2, 1, 3, 4])
! Pair with a triangle of height / diameter < irr_q, sizes in a ratio < irr_h or a mid
! node moved > irr_t chords in the chord plane: far_irr steps up the degree list far_l;
! strongly curved (larger sagitta_q > far_q): far_up steps.
  real(dp), parameter :: irr_q = 0.3_dp, irr_h = 0.4_dp, irr_t = 0.02_dp
  integer, parameter :: far_irr = 2
  real(dp), parameter :: far_q = 0.1_dp
  integer, parameter :: far_up = 3
  integer, parameter :: far_l(15) = [10, 12, 13, 14, 17, 18, 20, 22, 24, 26, 28, 30, 32, &
       34, 36]
! Touching orders n (4) at p = 1 per kd band (touch_kd), shape band and class (vertex,
! edge, self); rows as tab:cv-ftouch.  Shape band 1 + count (q < touch_qb or
! a < touch_ab), q least height / diameter, a pair_angle.  Vertex pair, a < touch_aa (i),
! i = 2 for q < touch_qb (2): angle row touch_na (.., i).  Edge pair: kd band of |k|
! (longest distance in the pair) / 2.  Last kd band: n (1) + 2 (p - 1).
  real(dp), parameter :: touch_kd(4) = [2.0_dp, 4.0_dp, 8.0_dp, 12.0_dp]
  real(dp), parameter :: touch_qb(2) = [0.65_dp, 0.3_dp]
  real(dp), parameter :: touch_ab(2, 3) = reshape([45.0_dp, 0.0_dp, 90.0_dp, 30.0_dp, &
       0.0_dp, 0.0_dp], [2, 3])
  integer, parameter :: touch_n(4, 5, 3, 3) = reshape([ &
        8,  7,  9,  7,  9,  7,  9,  7, 13,  9, 10,  9, 16, 11, 11, 10, 19, 12, 13, 12, &
        8, 10, 12,  8,  9, 10, 12,  8, 12, 11, 14, 10, 16, 13, 14, 12, 19, 14, 14, 13, &
        8, 15, 13, 12,  9, 15, 12, 12, 12, 15, 13, 12, 15, 16, 14, 15, 18, 18, 16, 17, &
        8,  8,  8,  8,  8,  8,  8,  9, 12, 12, 12, 12, 14, 14, 12, 13, 16, 16, 12, 15, &
        8,  8, 20, 15,  8,  8, 20, 15, 11, 11, 20, 15, 13, 13, 20, 17, 15, 15, 20, 20, &
       12, 12, 20, 17, 12, 12, 20, 17, 12, 12, 20, 17, 14, 14, 20, 21, 16, 16, 20, 24, &
        8,  7,  6, 10,  8,  7,  7, 10,  9,  9,  9, 10, 11, 11, 11, 11, 13, 13, 13, 13, &
        8,  7,  6, 14,  8,  7,  6, 14,  9,  9,  9, 14, 11, 11, 11, 14, 13, 13, 13, 15, &
        9,  8,  7, 21,  8,  7,  6, 21,  9,  9,  8, 21, 10, 10, 10, 21, 12, 12, 11, 21], &
       [4, 5, 3, 3])
  real(dp), parameter :: touch_aa(2) = [45.0_dp, 80.0_dp]
  integer, parameter :: touch_na(4, 5, 2) = reshape([ &
        7, 11, 18, 10,  9, 11, 17, 10, 11, 11, 18, 11, 13, 12, 18, 12, 16, 14, 19, 13, &
       10, 27, 21, 22, 10, 27, 21, 22, 13, 27, 22, 22, 14, 27, 21, 22, 17, 27, 21, 22], &
       [4, 5, 2])
! Open edge pair: q >= open_q, local wedge >= open_a (degrees), mid nodes / chord moved
! <= open_s, <= open_t in the chord plane: n = open_n (.., kd band, 1 for q < touch_qb(1),
! 2 above).
  real(dp), parameter :: open_q = 0.45_dp, open_a = 80.0_dp, open_s = 0.05_dp, &
       open_t = 0.02_dp
  integer, parameter :: open_n(4, 5, 2) = reshape([ &
        7,  7,  8, 10,  8,  8,  9, 10, 11, 11, 12, 13, 14, 14, 12, 15, 15, 15, 12, 18, &
        7,  7,  8,  8,  8,  8,  8,  8, 11, 11, 10, 12, 14, 14, 11, 14, 16, 16, 11, 16], &
       [4, 5, 2])
! Regular pair: q >= reg_q, sagitta / chord <= reg_s, in-plane shift <= reg_t heights;
! vertex pair also h (ratio_h) >= reg_h.
  real(dp), parameter :: reg_q = 0.45_dp, reg_s = 0.085_dp, reg_t = 0.025_dp, &
       reg_h = 0.8_dp
! Vertex and edge pairs: n >= low_n (.., i) + p - 1 in case i of low_case (small angle,
! thin or unlike triangles).
  integer, parameter :: low_n(4, 17) = reshape([ &
        0, 12, 13, 11,  0, 18,  0, 16,  0,  0, 16,  0,  0, 14, 20, 12,  0,  0, 20,  0, &
        0,  0, 30,  0,  0,  0, 30,  0,  0,  0,  0, 22, 11,  9,  0,  8,  0,  0, 28, 24, &
        9, 15,  0, 12,  0, 13,  0, 12,  0, 12,  0, 12,  0,  9,  0,  8, &
        0, 10, 13,  8,  0,  0,  0, 12,  0, 40, 32,  0], [4, 17])
! Skewed or bent pair, not open or regular: a mid node moved > skew_t heights in the
! chord plane, or sagitta / chord > bend_s (class): n >= hard_n + p - 1, then + hard_add
! (.., 2 for q < touch_qb (2), class).
  real(dp), parameter :: skew_t = 0.045_dp, bend_s(3) = [0.09_dp, 0.1_dp, 0.05_dp]
  integer, parameter :: hard_n(4, 3) = reshape([ &
        0,  0,  0, 12,  0,  0, 16, 14,  0,  0,  0,  0], [4, 3])
  integer, parameter :: hard_add(4, 2, 3) = reshape([ &
        5,  5,  4,  4,  5,  5,  4,  8,  4,  3,  0,  5,  4,  3,  6, 10, &
        4,  4,  4,  6,  7,  5,  5, 11], [4, 2, 3])
! Edge pair whose local wedge is below bent_a and bent_d below the chord wedge (degrees):
! n (3 : 4) >= bent_n.
  real(dp), parameter :: bent_a = 30.0_dp, bent_d = 5.0_dp
  integer, parameter :: bent_n(2) = [32, 24]
! Fast preset (order -1, kd < fast_kd; tab:cv-fast): touching n (4) per band (regular,
! other) and class, vertex angle row fast_na; near outer order (p = 1, > 1), remainder;
! far degree fast_d (kd band, r band, p), rows as tab:cv-fastd.
  real(dp), parameter :: fast_kd = 4.0_dp
  integer, parameter :: fast_touch(4, 2, 3) = reshape([ &
        5,  4,  5,  4,  5,  8,  9,  6, &
        5,  5,  5,  5,  5,  5,  5,  5, &
        5,  4,  4,  6,  6,  5,  4, 11], [4, 2, 3])
  integer, parameter :: fast_na(4) = [5, 10, 14, 9]
  integer, parameter :: fast_near(2) = [6, 8], fast_rem = 6
  integer, parameter :: fast_d(3, 7, 3) = reshape([ &
       14, 14, 10,  8,  8,  8,  8, &
       14, 12, 10,  8,  8,  6,  6, &
       14, 12, 10,  8,  8,  8,  6, &
       17, 17, 17, 10,  8,  8,  8, &
       14, 14, 14, 10,  8,  8,  8, &
       14, 12, 12, 10,  8,  8,  8, &
       20, 18, 18, 14, 10,  9,  8, &
       20, 18, 18, 14, 10, 10,  8, &
       20, 17, 17, 12, 10, 10, 10], &
       [3, 7, 3], order=[2, 1, 3])
! Thin shapes: q < touch_q (i) adds touch_add (i) points to the sinh variables touch_dim
! of the class (vertex, edge, self).
  real(dp), parameter :: touch_q(2) = [0.12_dp, 0.06_dp]
  integer, parameter :: touch_add(0:2) = [0, 6, 14]
  logical, parameter :: touch_dim(4, 3) = reshape([.false., .true., .true., .true., &
       .false., .false., .true., .true., .false., .false., .false., .true.], [4, 3])
! Rotated family, edge pair: its sagitta / chord above rot_q adds rot_add points.
  real(dp), parameter :: rot_q = 0.2_dp
  integer, parameter :: rot_add = 6
! Near orders (tab:cv-nord): outer order near_outer(p), + near_outq if test
! sagitta / chord > near_q; remainder near_rem (source sagitta / chord <= near_q or not,
! p = 1 or > 1, kd band).  Test / source diameter < near_small: remainder >= near_wide,
! near_top at r < near_close.
! Height / diameter < near_slim at r < near_close: source, remainder + near_add(p), >=
! near_wide; test, outer order + near_outq.  Source thin (q < near_slim) or a mid
! node moved > near_t chords in the chord plane, any r: remainder >= near_irr
! (kd <= 8, above).
  real(dp), parameter :: near_q = 0.08_dp
  real(dp), parameter :: near_kd(4) = [2.0_dp, 4.0_dp, 8.0_dp, 12.0_dp]
  integer, parameter :: near_outer(3) = [10, 12, 14], near_outq = 2
  integer, parameter :: near_rem(2, 2, 5) = reshape([ &
        8, 12, 10, 12,  8, 10, 10, 12, 10, 12, 14, 16, 14, 16, 16, 20, 24, 24, 20, 24], &
       [2, 2, 5])
  real(dp), parameter :: near_small = 0.4_dp, near_slim = 0.3_dp, near_close = 0.1_dp
  integer, parameter :: near_wide = 20, near_irr(2) = [20, 24], near_top = 32, &
       near_add(3) = [4, 4, 12]
  real(dp), parameter :: near_t = 0.005_dp
! Outer points at >= point_ratio source diameters: far rule of degree near_far; order > 0:
! n x n, n >= near_farn.
  integer, parameter :: near_far = 30, near_farn = 16
! Points: near if distance / diameter < point_ratio; graded rule of point_rem points
! (distance band point_r, kd band point_kd).  Far: degree >= point_d (r band point_far);
! rotated source in the last r band: >= point_dr (kd band point_dk); sagitta / chord
! > point_q: far_up steps up.
  real(dp), parameter :: point_ratio = 0.3_dp
  real(dp), parameter :: point_r(2) = [0.02_dp, 0.15_dp]
  real(dp), parameter :: point_kd(2) = [6.0_dp, 8.0_dp]
  integer, parameter :: point_rem(3, 3) = reshape([ &
       28, 28, 24, 32, 28, 24, 32, 32, 28], [3, 3])
  real(dp), parameter :: point_q = 0.05_dp, point_far(2) = [0.45_dp, 0.6_dp]
  integer, parameter :: point_d(3) = [36, 32, 18]
  real(dp), parameter :: point_dk(2) = [8.0_dp, 12.0_dp]
  integer, parameter :: point_dr(3) = [20, 22, 26]
! Plane wave, n x f: least pm_pw_order (its weight has 1/jd, no polynomial).
  integer, parameter :: pw_rot = 9

contains

!=========================================================================================
! Class kind and r = gap / larger chord diameter (tab:cv-classes); shared vertex: equal
! coordinates.

  pure subroutine pm_cclassify(ft, fs, kind, r)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: ft, fs
    integer, intent(out) :: kind
    real(dp), intent(out) :: r

! Local variables
    integer, parameter :: ng = (sg + 1)*(sg + 2)/2
    real(dp) :: vt(3, 3), vs(3, 3), ct(3), cs(3), rt, rs, dm, d2
    real(dp) :: pt(3, ng), ps(3, ng), j1(3), j2(3), x(3), y(3), u(2), d
    integer :: i, j, n

    vt = ft%v
    vs = fs%v
    kind = 0
    do i = 1, 3
      do j = 1, 3
        if (sum(abs(vt(:, i) - vs(:, j))).le.0.0_dp) kind = kind + 1
      end do
    end do
    dm = max(ft%dm, fs%dm)
    ct = sum(vt, 2)/3
    cs = sum(vs, 2)/3
    rt = 0
    rs = 0
    do i = 1, 3
      rt = max(rt, norm2(vt(:, i) - ct))
      rs = max(rs, norm2(vs(:, i) - cs))
    end do
    r = (norm2(ct - cs) - rt - rs)/dm
    if (r.ge.far_sphere .and. kind.eq.0) return
    n = 0
    do i = 0, sg
      do j = 0, sg - i
        n = n + 1
        call pm_cpoint(ft%c, real(i, dp)/sg, real(j, dp)/sg, pt(:, n), j1, j2)
        call pm_cpoint(fs%c, real(i, dp)/sg, real(j, dp)/sg, ps(:, n), j1, j2)
      end do
    end do
    d2 = huge(d2)
    do i = 1, ng
      do j = 1, ng
        d = sum((pt(:, i) - ps(:, j))**2)
        if (d.ge.d2) cycle
        d2 = d
        x = pt(:, i)
      end do
    end do
    r = sqrt(d2)/dm
    ! Samples overestimate the gap: project to and fro from the closest sample.
    if (kind.eq.0 .and. r.lt.gap_refine) then
      do i = 1, gap_rounds
        call pm_cnear_tri_dist(fs%c, x, d, u)
        call pm_cpoint(fs%c, u(1), u(2), y, j1, j2)
        call pm_cnear_tri_dist(ft%c, y, d, u)
        call pm_cpoint(ft%c, u(1), u(2), x, j1, j2)
      end do
      r = min(r, d/dm)
    end if
    if (kind.eq.0 .and. r.lt.far_ratio) kind = pm_ckind_near

! Finished
    return
  end subroutine pm_cclassify


!=========================================================================================
! Far rule degree of a pair at distance r, kd: fast preset, or frozen, far_up steps up the
! list far_l if strongly curved.

  pure integer function pm_cfar_pair(ft, fs, r, kd, fast)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: ft, fs
    real(dp), value :: r, kd
    logical, value :: fast

    if (fast) then
      pm_cfar_pair = pm_cfast_far(r, kd, ft%p)
    else
      pm_cfar_pair = pm_cfar_degree(r, kd, ft%p, ft%rot .or. fs%rot)
      if (max(sagitta_q(ft), sagitta_q(fs)).gt.far_q) then
        pm_cfar_pair = far_step(pm_cfar_pair, far_up)
      else if (irregular(ft, fs)) then
        pm_cfar_pair = far_step(pm_cfar_pair, far_irr)
      end if
    end if

! Finished
    return
  end function pm_cfar_pair


!=========================================================================================
! True if ft, fs are thin, of unlike size or with mid nodes moved in the plane (irr_*).

  pure logical function irregular(ft, fs)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: ft, fs

! Local variables
    real(dp) :: t(2)

    irregular = min(ft%dm, fs%dm).lt.irr_h*max(ft%dm, fs%dm) .or. &
         min(shape_q(ft), shape_q(fs)).lt.irr_q
    if (irregular) return
    t = max(shift_q(ft), shift_q(fs))
    irregular = t(1).gt.irr_t

! Finished
    return
  end function irregular


!=========================================================================================
! Far rule degree d raised by steps entries of far_l.

  pure integer function far_step(d, steps)
    implicit none

! Parameters
    integer, value :: d, steps

    far_step = far_l(min(size(far_l), count(far_l.le.d) + steps))

! Finished
    return
  end function far_step


!=========================================================================================
! Frozen far rule degree at distance r, kd, degree p; rot: rotated source.

  pure integer function pm_cfar_degree(r, kd, p, rot)
    implicit none

! Parameters
    real(dp), value :: r, kd
    integer, value :: p
    logical, value :: rot

    pm_cfar_degree = far_d(1 + count(kd.gt.far_kd), 1 + count(r.ge.far_r), p, &
         merge(1, 0, rot))

! Finished
    return
  end function pm_cfar_degree


!=========================================================================================
! Fast far rule degree at distance r, kd < fast_kd, degree p.

  pure integer function pm_cfast_far(r, kd, p)
    implicit none

! Parameters
    real(dp), value :: r, kd
    integer, value :: p

    pm_cfast_far = fast_d(1 + count(kd.gt.far_kd(1:2)), 1 + count(r.ge.far_r), p)

! Finished
    return
  end function pm_cfast_far


!=========================================================================================
! Frozen touching orders n (4) of class kind at kd: points in xi, e1 and the last two
! variables (edge: side and ray of edge_rule).

  pure subroutine pm_ctouch_order(ft, fs, kind, kd, n)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: ft, fs
    integer, value :: kind
    real(dp), value :: kd
    integer, intent(out) :: n(4)

! Local variables
    real(dp) :: q, a, x, w, s, t(2)
    integer :: kb, ia, i
    logical :: open, reg, low(size(low_n, 2))

    q = min(shape_q(ft), shape_q(fs))
    a = pair_angle(ft, fs, kind)
    s = max(sagitta_q(ft), sagitta_q(fs))
    t = max(shift_q(ft), shift_q(fs))
    reg = q.ge.reg_q .and. s.le.reg_s .and. t(2).le.reg_t
    x = kd
    w = a
    open = .false.
    if (kind.eq.pm_ckind_edge) then
      x = kd*edge_extent(ft, fs)/2
      w = local_wedge(ft, fs)
      open = q.ge.open_q .and. w.ge.open_a .and. s.le.open_s .and. t(1).le.open_t
    end if
    kb = 1 + count(x.gt.touch_kd)
    ia = merge(2, 1, q.lt.touch_qb(2))
    if (kind.eq.pm_ckind_vertex .and. a.lt.touch_aa(ia)) then
      n = touch_na(:, kb, ia)
    else if (open) then
      n = open_n(:, kb, merge(2, 1, q.ge.touch_qb(1)))
    else
      n = touch_n(:, kb, 1 + count(q.lt.touch_qb .or. a.lt.touch_ab(:, kind)), kind)
    end if
    n = n + ft%p - 1 + merge(touch_add(count(q.lt.touch_q)), 0, touch_dim(:, kind))
    if (kb.gt.size(touch_kd)) n(1) = n(1) + 2*(ft%p - 1)
    if (kind.eq.pm_ckind_edge) then
      if ((ft%rot .and. sagitta_q(ft).gt.rot_q) .or. &
           (fs%rot .and. sagitta_q(fs).gt.rot_q)) n = n + rot_add
      if (w.lt.min(bent_a, a - bent_d)) n(3:4) = max(n(3:4), bent_n + ft%p - 1)
    end if
    low = low_case(ft, fs, kind, q, w, reg)
    do i = 1, size(low)
      if (low(i)) n = max(n, low_n(:, i) + ft%p - 1)
    end do
    if (.not.(open .or. reg) .and. (t(2).gt.skew_t .or. s.gt.bend_s(kind))) &
         n = max(n, hard_n(:, kind) + ft%p - 1) + hard_add(:, ia, kind)
    n = min(n, pm_gauss_max_n)

! Finished
    return
  end subroutine pm_ctouch_order


!=========================================================================================
! Cases of low_n at shape q and angle a [deg] (vertex: pair_angle, edge: local_wedge);
! h: singular point of the ratio variable of a vertex pair (ratio_h). 59.5: no change of
! orders by round-off at equilateral triangles.

  pure function low_case(ft, fs, kind, q, a, reg) result(low)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: ft, fs
    integer, value :: kind
    real(dp), value :: q, a
    logical, value :: reg
    logical :: low(size(low_n, 2))

! Local variables
    real(dp) :: h
    integer :: ot(3), os(3)

    low = .false.
    if (kind.eq.pm_ckind_edge) low(10) = a.lt.45
    if (kind.ne.pm_ckind_vertex) return
    call local_orders(ft, fs, ot, os)
    h = min(ratio_h(ft, ot, fs, os), ratio_h(fs, os, ft, ot))
    if (reg .and. h.ge.reg_h) then
      low(12) = a.lt.45
      low(13) = a.lt.53
      low(14) = a.lt.59.5_dp
      low(15) = h.lt.1.3_dp .and. a.lt.70
      low(16) = h.lt.1.3_dp .and. a.lt.59.5_dp
      return
    end if
    low(1) = a.lt.59.5_dp
    low(2) = a.lt.80 .and. (q.lt.0.45_dp .or. h.lt.0.6_dp)
    low(3) = h.lt.1
    low(4) = h.lt.1 .and. a.lt.80
    low(5) = h.lt.0.6_dp
    low(6) = h.lt.0.6_dp .and. a.lt.55
    low(7) = h.lt.0.3_dp
    low(8) = h.lt.0.3_dp .and. a.lt.80
    low(9) = max(sagitta_q(ft), sagitta_q(fs)).gt.0.05_dp
    low(11) = a.lt.45
    low(17) = a.lt.45 .and. q.lt.touch_qb(2)

! Finished
    return
  end function low_case


!=========================================================================================
! Fast touching orders n (4) of class kind; bands and rows as pm_ctouch_order.

  pure function pm_cfast_touch(ft, fs, kind) result(n)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: ft, fs
    integer, value :: kind
    integer :: n(4)

! Local variables
    real(dp) :: q, a

    q = min(shape_q(ft), shape_q(fs))
    a = pair_angle(ft, fs, kind)
    if (kind.eq.pm_ckind_vertex .and. a.lt.touch_ab(1, kind) .and. q.ge.touch_q(1)) then
      n = fast_na
    else
      n = fast_touch(:, merge(1, 2, q.ge.touch_qb(1) .and. a.ge.touch_ab(1, kind)), kind)
    end if
    n = n + ft%p - 1 + merge(touch_add(count(q.lt.touch_q)), 0, touch_dim(:, kind))

! Finished
    return
  end function pm_cfast_touch


!=========================================================================================
! Frozen near orders at r = gap / larger diameter and kd: outer order n, remainder nrem;
! fast: fast preset.

  pure subroutine pm_cnear_order(ft, fs, r, kd, fast, n, nrem)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: ft, fs
    real(dp), value :: r, kd
    logical, value :: fast
    integer, intent(out) :: n, nrem

! Local variables
    real(dp) :: t(2)
    integer :: ip

    ip = min(fs%p, 2)
    n = near_outer(fs%p) + merge(near_outq, 0, sagitta_q(ft).gt.near_q)
    nrem = near_rem(merge(1, 2, sagitta_q(fs).le.near_q), ip, 1 + count(kd.gt.near_kd))
    if (ft%dm.lt.near_small*fs%dm) then
      nrem = merge(near_top, max(nrem, near_wide), r.lt.near_close)
    else if (r.lt.near_close .and. shape_q(fs).lt.near_slim) then
      nrem = min(max(nrem + near_add(fs%p), near_wide), near_top)
    end if
    if (r.lt.near_close .and. shape_q(ft).lt.near_slim) n = n + near_outq
    t = shift_q(fs)
    if (t(1).gt.near_t .or. shape_q(fs).lt.near_slim) &
         nrem = max(nrem, near_irr(1 + count(kd.gt.near_kd(3:3))))
    if (fast) n = fast_near(ip)
    if (fast) nrem = fast_rem

! Finished
    return
  end subroutine pm_cnear_order


!=========================================================================================
! Frozen orders of fs at x, sampled distance / diameter rr: near, distance band ir and
! remainder nrem; far, ir 0 and rule degree d.

  pure subroutine pm_cpoint_order(fs, x, kd, rr, ir, nrem, d)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: fs
    real(dp), intent(in) :: x(3)
    real(dp), value :: kd, rr
    integer, intent(out) :: ir, nrem, d

! Local variables
    real(dp) :: dist, uf(2)
    integer :: ib

    ir = 0
    nrem = 0
    d = 0
    if (rr.lt.point_ratio) then
      call pm_cnear_tri_dist(fs%c, x, dist, uf)
      ir = 1 + count(dist.ge.point_r*fs%dm)
      nrem = point_rem(ir, 1 + count(kd.gt.point_kd))
      return
    end if
    ib = 1 + count(rr.ge.point_far)
    d = max(pm_cfar_degree(rr, kd, fs%p, fs%rot), point_d(ib))
    if (fs%rot .and. ib.eq.3) d = max(d, point_dr(1 + count(kd.gt.point_dk)))
    if (sagitta_q(fs).gt.point_q) d = max(d, min(far_step(d, far_up), point_d(1)))

! Finished
    return
  end subroutine pm_cpoint_order


!=========================================================================================
! Height on the longest chord / diameter of the chord triangle of f.

  pure real(dp) function shape_q(f)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: f

    shape_q = norm2(cross3(f%v(:, 2) - f%v(:, 1), f%v(:, 3) - f%v(:, 1)))/f%dm**2

! Finished
    return
  end function shape_q


!=========================================================================================
! Largest sagitta / chord of the edges of f, for the limits *_q here.  pm_cnear_setup has
! the same ratio with other rounding (limit mild_q): do not merge.

  pure real(dp) function sagitta_q(f)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: f

    sagitta_q = max(norm2(f%c(:, 4))/norm2(f%v(:, 2) - f%v(:, 1)), &
         norm2(f%c(:, 6))/norm2(f%v(:, 3) - f%v(:, 1)), &
         norm2(f%c(:, 4) - f%c(:, 5) + f%c(:, 6))/norm2(f%v(:, 3) - f%v(:, 2)))/4

! Finished
    return
  end function sagitta_q


!=========================================================================================
! Largest shift of a mid node of f in the plane of the chords / its chord (1), / the least
! height of f (2).

  pure function shift_q(f) result(t)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: f
    real(dp) :: t(2)

! Local variables
    real(dp) :: n(3), d(3, 3), l(3), a
    integer :: i

    d(:, 1) = f%c(:, 4)/4
    d(:, 2) = f%c(:, 6)/4
    d(:, 3) = d(:, 1) + d(:, 2) - f%c(:, 5)/4
    l = [norm2(f%v(:, 2) - f%v(:, 1)), norm2(f%v(:, 3) - f%v(:, 1)), norm2(f%v(:, 3) - &
         f%v(:, 2))]
    n = cross3(f%v(:, 2) - f%v(:, 1), f%v(:, 3) - f%v(:, 1))
    a = norm2(n)
    n = n/a
    t = 0
    do i = 1, 3
      t = max(t, norm2(d(:, i) - dot_product(d(:, i), n)*n)*[1/l(i), f%dm/a])
    end do

! Finished
    return
  end function shift_q


!=========================================================================================
! Edge pair: longest vertex distance / larger chord diameter (1 to 2).

  pure real(dp) function edge_extent(ft, fs)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: ft, fs

! Local variables
    integer :: ot(3), os(3)

    call local_orders(ft, fs, ot, os)
    edge_extent = max(1.0_dp, norm2(ft%v(:, ot(3)) - fs%v(:, os(3)))/max(ft%dm, fs%dm))

! Finished
    return
  end function edge_extent


!=========================================================================================
! Chord angle [deg] of a touching pair: edge, wedge at the common edge (180 flat);
! vertex, least angle between the two sectors; self, 180.

  pure real(dp) function pair_angle(ft, fs, kind)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: ft, fs
    integer, value :: kind

! Local variables
    real(dp), parameter :: deg = 180/acos(-1.0_dp)
    real(dp) :: t(3, 2), s(3, 2), e(3), c
    integer :: ot(3), os(3), i

    pair_angle = 180
    if (kind.eq.pm_ckind_self) return
    call local_orders(ft, fs, ot, os)
    if (kind.eq.pm_ckind_edge) then
      e = ft%v(:, ot(2)) - ft%v(:, ot(1))
      e = e/norm2(e)
      t(:, 1) = ft%v(:, ot(3)) - ft%v(:, ot(1))
      s(:, 1) = fs%v(:, os(3)) - fs%v(:, os(1))
      t(:, 1) = t(:, 1) - dot_product(t(:, 1), e)*e
      s(:, 1) = s(:, 1) - dot_product(s(:, 1), e)*e
      c = dot_product(t(:, 1), s(:, 1))/(norm2(t(:, 1))*norm2(s(:, 1)))
    else
      do i = 1, 2
        t(:, i) = ft%v(:, ot(i + 1)) - ft%v(:, ot(1))
        t(:, i) = t(:, i)/norm2(t(:, i))
        s(:, i) = fs%v(:, os(i + 1)) - fs%v(:, os(1))
        s(:, i) = s(:, i)/norm2(s(:, i))
      end do
      c = max(sector_cos(s(:, 1), t), sector_cos(s(:, 2), t), sector_cos(t(:, 1), s), &
           sector_cos(t(:, 2), s))
    end if
    pair_angle = deg*acos(max(-1.0_dp, min(1.0_dp, c)))

! Finished
    return
  end function pair_angle


!=========================================================================================
! Largest cosine between the unit vector e and the plane sector of the unit vectors a.

  pure real(dp) function sector_cos(e, a)
    implicit none

! Parameters
    real(dp), intent(in) :: e(3), a(3, 2)

! Local variables
    real(dp) :: n(3), p(3)

    n = cross3(a(:, 1), a(:, 2))
    n = n/norm2(n)
    p = e - dot_product(e, n)*n
    sector_cos = max(dot_product(e, a(:, 1)), dot_product(e, a(:, 2)))
    ! Projection inside the sector: cosine |p|.
    if (dot_product(cross3(a(:, 1), p), n).ge.0 .and. &
         dot_product(cross3(p, a(:, 2)), n).ge.0) sector_cos = max(sector_cos, norm2(p))

! Finished
    return
  end function sector_cos


!=========================================================================================
! Edge pair: least wedge [deg] of the curved surfaces at the common edge (ends, middle).

  pure real(dp) function local_wedge(ft, fs)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: ft, fs

! Local variables
    real(dp), parameter :: deg = 180/acos(-1.0_dp)
    real(dp) :: t(3), s(3), c
    integer :: ot(3), os(3), i

    call local_orders(ft, fs, ot, os)
    c = -1
    do i = 0, 2
      t = conormal(ft%c, ot, i/2.0_dp)
      s = conormal(fs%c, os, i/2.0_dp)
      c = max(c, dot_product(t, s))
    end do
    local_wedge = deg*acos(max(-1.0_dp, min(1.0_dp, c)))

! Finished
    return
  end function local_wedge


!=========================================================================================
! Unit conormal (into the triangle) of the map c on the edge o (1), o (2) at parameter t.

  pure function conormal(c, o, t) result(v)
    implicit none

! Parameters
    real(dp), intent(in) :: c(3, 6)
    integer, intent(in) :: o(3)
    real(dp), value :: t
    real(dp) :: v(3)

! Local variables
    real(dp), parameter :: corner(2, 3) = reshape([0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, &
         0.0_dp, 1.0_dp], [2, 3])
    real(dp) :: u(2), d(2), y(3), j1(3), j2(3), e(3)

    d = corner(:, o(2)) - corner(:, o(1))
    u = corner(:, o(1)) + t*d
    call pm_cpoint(c, u(1), u(2), y, j1, j2)
    e = d(1)*j1 + d(2)*j2
    d = corner(:, o(3)) - u
    v = d(1)*j1 + d(2)*j2
    v = v - dot_product(v, e)/dot_product(e, e)*e
    v = v/norm2(v)

! Finished
    return
  end function conormal


!=========================================================================================
! h of ratio_rule.

  pure real(dp) function ratio_h(fx, ox, fy, oy)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: fx, fy
    integer, intent(in) :: ox(3), oy(3)

! Local variables
    real(dp) :: a(3), b(3)

    a = fx%v(:, ox(2)) - fx%v(:, ox(1))
    b = fx%v(:, ox(3)) - fx%v(:, ox(2))
    ratio_h = norm2(a + min(max(-dot_product(a, b)/dot_product(b, b), 0.0_dp), 1.0_dp)*b)
    ratio_h = 2*ratio_h/max(norm2(fy%v(:, oy(2)) - fy%v(:, oy(1))), &
         norm2(fy%v(:, oy(3)) - fy%v(:, oy(1))))

! Finished
    return
  end function ratio_h

end module pm_corders
