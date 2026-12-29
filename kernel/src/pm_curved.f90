! Curved (6-node) triangles: pair classes, far, touching and near routes, point
! potentials, plane-wave moments (handbook ch:curved).  y(u) = sum_m c_m u^m;
! f dS = J fh du, div f dS = dh du.  Blocks as pm_compose, C = curl A:
! zl = -ik [<f, A> - <div f, Phi>/k^2], znl = -ik <n x f, A + grad Phi/k^2>,
! zk = <f, C>, znk = <n x f, C>.
!
! class              test (pm_cclassify)     routine        orders          handbook
! self, edge, vertex 3, 2, 1 shared vertices touch_blocks   pm_ctouch_order sec:cv-touch
! near               gap/diam < far_ratio    near_blocks    pm_cnear_order  sec:cv-near
! far                else                    far_blocks     pm_cfar_degree  tab:cv-ffar
! point              off the surface         pm_cpotentials pm_cpoint_order sec:cv-ops
! plane wave         -                       pm_cpw         pm_pw_order     sec:cv-orders

module pm_curved
! Constants
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use pm_kinds, only: dp, pi4, pm_status_ok, pm_err_invalid_argument, &
       pm_err_nonfinite_input
! Interfaces
  use pm_shapes, only: pm_max_shapes, pm_shape_eval, node_abc
  use pm_quadrature, only: pm_gauss_1d, pm_gauss_max_n, pm_sinh_max, pm_tri_rule, &
       pm_tri_index, pm_tri_max_degree, pm_tri_max_points
  use pm_tables, only: tri_start
  use pm_geom, only: cross3, tri_check
  use pm_fmath, only: pm_eik
  use pm_pw, only: pm_pw_order
  use pm_moments, only: far_ratio, far_sphere, finite_block
  use pm_compose, only: pm_max_bf, pm_op_l, pm_op_nl, pm_op_k, pm_op_nk
  use pm_near, only: pm_near_level, pm_near_center, pm_near_line
  use pm_cnear, only: pm_cnear_src, pm_cnear_setup, pm_cnear_potentials, &
       pm_cnear_monomials, pm_crot_weights, pm_cnear_closest, pm_cnear_line, &
       pm_cnear_tri_dist

  implicit none

! Private by default.
  private

! Public entities.
! Entries
  public :: pm_ctested_pair, pm_cpotentials, pm_cpw
! Set-up
  public :: pm_cfamily, pm_cfamily_set, pm_cfamily_rotate, pm_cpoint
! Classes and orders
  public :: pm_cclassify, gap_min
  public :: pm_ckind_far, pm_ckind_vertex, pm_ckind_edge, pm_ckind_self, pm_ckind_near
  public :: pm_ctouch_order, pm_cnear_order, pm_cfar_degree, pm_cpoint_order
  public :: pm_cfast_touch, pm_cfast_far

! Constant definitions
  integer, parameter :: ms = pm_max_shapes
! Operator sets: A and Phi, test side n x f, curl A, a gradient of g, all.
  integer, parameter :: op_pot = pm_op_l + pm_op_nl
  integer, parameter :: op_n = pm_op_nl + pm_op_nk
  integer, parameter :: op_curl = pm_op_k + pm_op_nk
  integer, parameter :: op_grad = pm_op_nl + op_curl
  integer, parameter :: op_all = pm_op_l + op_grad
! Pair classes; 1, 2, 3 = shared vertices.
  integer, parameter :: pm_ckind_far = 0
  integer, parameter :: pm_ckind_vertex = 1
  integer, parameter :: pm_ckind_edge = 2
  integer, parameter :: pm_ckind_self = 3
  integer, parameter :: pm_ckind_near = 4
! Frozen orders: kd = |k| (larger chord diameter) <= kd_max (16, rounded up).
  real(dp), parameter :: kd_max = 16*(1 + 1.0e-12_dp)
! Near: no shared vertex, gap / larger diameter < far_ratio; gap sampled (sg + 1 per
! edge) if the bounding-sphere gap ratio is below far_sphere (both as pm_moments).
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
! Strongly curved pair (larger sagitta_q > far_q): far_up steps up the degree list far_l.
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
  integer, parameter :: low_n(4, 16) = reshape([ &
        0, 12, 13, 11,  0, 18,  0, 16,  0,  0, 16,  0,  0, 14, 20, 12,  0,  0, 20,  0, &
        0,  0, 30,  0,  0,  0, 30,  0,  0,  0,  0, 22, 11,  9,  0,  8,  0,  0, 28, 24, &
        9, 15,  0, 12,  0, 13,  0, 12,  0, 12,  0, 12,  0,  9,  0,  8, &
        0, 10, 13,  8,  0,  0,  0, 12], [4, 16])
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
  integer, parameter :: touch_na(4, 5, 2) = reshape([ &
        7, 11, 18, 10,  9, 11, 17, 10, 11, 11, 18, 11, 13, 12, 18, 12, 16, 14, 19, 13, &
       10, 27, 21, 22, 10, 27, 21, 22, 11, 27, 22, 22, 14, 27, 21, 22, 17, 27, 21, 22], &
       [4, 5, 2])
! Fast preset (order -1, kd < fast_kd, error 3e-4): touching n (4) per band (regular,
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
! p = 1 or > 1, kd band); oscillation points per panel <= near_extra.
! Test / source diameter < near_small: remainder >= near_wide, near_top at r < near_close.
! Height / diameter < near_slim at r < near_close: source, remainder + near_add(p), >=
! near_wide; test, outer order + near_outq.
  real(dp), parameter :: near_q = 0.08_dp
  real(dp), parameter :: near_kd(4) = [2.0_dp, 4.0_dp, 8.0_dp, 12.0_dp]
  integer, parameter :: near_outer(3) = [10, 12, 14], near_outq = 2
  integer, parameter :: near_rem(2, 2, 5) = reshape([ &
        8, 12, 10, 12,  8, 10, 10, 12, 10, 12, 14, 16, 14, 16, 16, 20, 24, 24, 20, 24], &
       [2, 2, 5])
  integer, parameter :: near_extra = 16
  real(dp), parameter :: near_small = 0.4_dp, near_slim = 0.3_dp, near_close = 0.1_dp
  integer, parameter :: near_wide = 20, near_top = 32, near_add(3) = [4, 4, 12]
! Outer points at >= point_ratio source diameters: far rule of degree near_far; order > 0:
! n x n, n >= near_farn.
  integer, parameter :: near_far = 30, near_farn = 16
! Apex of the near outer rule: among the edges of T at most near_tie times the least
! distance (edge of T to an edge of T') apart, the vertex opposite the longest one.
  real(dp), parameter :: near_tie = 2.0_dp
! Least gap / larger diameter of a near pair.
  real(dp), parameter :: gap_min = 1.0e-6_dp
! Samples per edge of the point distance (point potentials).
  integer, parameter :: sp = 6, np = (sp + 1)*(sp + 2)/2
! Points: near if distance / diameter < point_ratio; remainder point_rem (distance band
! point_r, kd band point_kd).  Far: degree >= point_d (r band point_far); rotated source
! in the last r band: >= point_dr (kd band point_dk).
  real(dp), parameter :: point_ratio = 0.3_dp
  real(dp), parameter :: point_r(2) = [0.02_dp, 0.1_dp]
  real(dp), parameter :: point_kd(2) = [6.0_dp, 8.0_dp]
  integer, parameter :: point_rem(3, 3) = reshape([ &
       28, 24, 20, 32, 24, 20, 32, 32, 24], [3, 3])
  real(dp), parameter :: point_far(2) = [0.45_dp, 0.6_dp]
  integer, parameter :: point_d(3) = [36, 32, 18]
  real(dp), parameter :: point_dk(2) = [8.0_dp, 12.0_dp]
  integer, parameter :: point_dr(3) = [20, 22, 24]
! Plane wave, n x f: least pm_pw_order (its weight has 1/jd, no polynomial).
  integer, parameter :: pw_rot = 9
! Points per dimension of the identity terms.
  integer, parameter :: gram_n = 12
! Regions of the relative rules (vertex, edge, self).
  integer, parameter :: regions(3) = [2, 5, 6]
! Side constant on the rows of region ir (0 none, 1 test, 2 source), per class.
  integer, parameter :: fix_side(6, 3) = reshape([ &
       1, 2, 0, 0, 0, 0, 0, 1, 0, 2, 0, 0, 1, 2, 2, 2, 1, 1], [6, 3])
! Touching sums W (mt, ms, c), c = 1 .. nw: test table w_t, source table w_s, divergence
! table w_q, block w_b (1 sl, 2 sd, 3 snl, 4 snd, 5 sk, 6 snk; ops bit b_op).
!   c                          block     test table  source table
!   1:4, 5:8, 9:12, 13:16      L nL K nK  1, 2        1, 1, 2, 2
!   c_div + 1                  L div      3           divergence
!   c_div + 2, 3               nL div     1, 2        divergence
!   c_div + 4 to 6             as c_div + 1 to 3, second part of a rotated source
!   c_div2 + 1, 2              L div      4           divergence, parts 1, 2
! Table 4: second part of the divergence of a rotated test function.
  integer, parameter :: nw = 24, c_div = 16, c_div2 = 22
  integer, parameter :: w_t(nw) = [ &
       1, 2, 1, 2, 1, 2, 1, 2, 1, 2, 1, 2, 1, 2, 1, 2, 3, 1, 2, 3, 1, 2, 4, 4]
  integer, parameter :: w_s(nw) = [ &
       1, 1, 2, 2, 1, 1, 2, 2, 1, 1, 2, 2, 1, 1, 2, 2, 0, 0, 0, 0, 0, 0, 0, 0]
  integer, parameter :: w_q(nw) = [ &
       0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 2, 2, 2, 1, 2]
  integer, parameter :: w_b(nw) = [ &
       1, 1, 1, 1, 3, 3, 3, 3, 5, 5, 5, 5, 6, 6, 6, 6, 2, 4, 4, 2, 4, 4, 2, 2]
  integer, parameter :: b_op(6) = [pm_op_l, pm_op_l, pm_op_nl, pm_op_nl, &
       pm_op_k, pm_op_nk]

! Type definitions
! Degree-p family on one triangle: map c (1, u, v, u^2, uv, v^2), nodal tables fh, dh,
! chord diameter dm, vertices v; rot: functions n x f, fm monomials of fh.
  type pm_cfamily
    integer :: p = 0, nbf = 0
    logical :: rot = .false.
    real(dp) :: c(3, 6), dm, v(3, 3)
    real(dp) :: fh(2, ms, pm_max_bf), dh(ms, pm_max_bf), fm(pm_max_bf, ms, 2)
  end type pm_cfamily


contains

!=========================================================================================
! Family on nodes x (vertices, then mid nodes opposite each vertex).  rwg: fh_a =
! l_a (u - u_a), dh = 2 l_a (l_a chord of edge a); else caller tables fh, dh.

  pure subroutine pm_cfamily_set(x, p, nbf, rwg, fh, dh, fam, status)
    implicit none

! Parameters
    real(dp), intent(in) :: x(3, 6)
    integer, value :: p, nbf
    logical, value :: rwg
    real(dp), intent(in) :: fh(:, :, :), dh(:, :)
    type(pm_cfamily), intent(out) :: fam
    integer, intent(out) :: status

! Local variables
    real(dp), parameter :: uv(2, 3) = reshape([0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, &
         1.0_dp], [2, 3])
    real(dp) :: l, cond
    integer :: m, a, j

    status = pm_err_invalid_argument
    if (p.lt.1 .or. p.gt.3 .or. nbf.lt.1 .or. nbf.gt.pm_max_bf) return
    if (rwg .and. (p.ne.1 .or. nbf.ne.3)) return
    status = pm_err_nonfinite_input
    if (.not.all(ieee_is_finite(x))) return
    call tri_check(x(:, 1:3), fam%dm, cond, status)
    if (status.ne.pm_status_ok) return
    m = (p + 1)*(p + 2)/2
    fam%p = p
    fam%nbf = nbf
    fam%v = x(:, 1:3)
    fam%c(:, 1) = x(:, 1)
    fam%c(:, 2) = 4*x(:, 6) - 3*x(:, 1) - x(:, 2)
    fam%c(:, 3) = 4*x(:, 5) - 3*x(:, 1) - x(:, 3)
    fam%c(:, 4) = 2*(x(:, 1) + x(:, 2)) - 4*x(:, 6)
    fam%c(:, 5) = 4*(x(:, 1) + x(:, 4) - x(:, 5) - x(:, 6))
    fam%c(:, 6) = 2*(x(:, 1) + x(:, 3)) - 4*x(:, 5)
    if (rwg) then
      do a = 1, 3
        l = norm2(x(:, mod(a, 3) + 1) - x(:, mod(a + 1, 3) + 1))
        do j = 1, 3
          fam%fh(:, j, a) = l*(uv(:, j) - uv(:, a))
        end do
        fam%dh(1:3, a) = 2*l
      end do
    else
      status = pm_err_nonfinite_input
      if (.not.(all(ieee_is_finite(fh(:, 1:m, 1:nbf))) .and. &
           all(ieee_is_finite(dh(1:m, 1:nbf))))) return
      fam%fh(:, 1:m, 1:nbf) = fh(:, 1:m, 1:nbf)
      fam%dh(1:m, 1:nbf) = dh(1:m, 1:nbf)
      status = pm_status_ok
    end if

! Finished
    return
  end subroutine pm_cfamily_set


!=========================================================================================
! Family n x f of the functions of fam (eq:cv-rot).

  pure subroutine pm_cfamily_rotate(fam)
    implicit none

! Parameters
    type(pm_cfamily), intent(inout) :: fam

    fam%rot = .true.
    call pm_cnear_monomials(fam%p, fam%nbf, fam%fh, fam%fm)

! Finished
    return
  end subroutine pm_cfamily_rotate


!=========================================================================================
! Point y and tangents j1, j2 at the reference point (u, v) (eq:cv-map).

  pure subroutine pm_cpoint(c, u, v, y, j1, j2)
    implicit none

! Parameters
    real(dp), intent(in) :: c(3, 6)
    real(dp), value :: u, v
    real(dp), intent(out) :: y(3), j1(3), j2(3)

    y = c(:, 1) + u*(c(:, 2) + u*c(:, 4) + v*c(:, 5)) + v*(c(:, 3) + v*c(:, 6))
    j1 = c(:, 2) + 2*u*c(:, 4) + v*c(:, 5)
    j2 = c(:, 3) + u*c(:, 5) + 2*v*c(:, 6)

! Finished
    return
  end subroutine pm_cpoint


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
! Blocks zl, znl, zk, znk and identity terms i4k, i4nk of one pair; ops as pm_compose.
! order 0 frozen; -1 fast (kd < fast_kd); > 0 points per dimension (near: outer and
! remainder).  Invalid argument: near pair too far for the curvature or in contact;
! order <= 0 and kd > kd_max.

  pure subroutine pm_ctested_pair(ft, fs, k, ops, order, zl, znl, zk, znk, i4k, i4nk, &
       status)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: ft, fs
    complex(dp), value :: k
    integer, value :: ops, order
    complex(dp), intent(inout) :: zl(:, :), znl(:, :), zk(:, :), znk(:, :)
    real(dp), intent(inout) :: i4k(:, :), i4nk(:, :)
    integer, intent(out) :: status

! Local variables
    real(dp) :: r, ka, kd
    integer :: kind, n, nrem, nf, nt(4), d
    logical :: fast

    status = pm_err_invalid_argument
    if (ft%p.lt.1 .or. ft%p.ne.fs%p .or. ops.lt.1 .or. ops.gt.op_all .or. &
         order.lt.-1 .or. order.gt.pm_gauss_max_n) return
    status = pm_err_nonfinite_input
    if (.not.(ieee_is_finite(real(k)) .and. ieee_is_finite(aimag(k)))) return
    status = pm_err_invalid_argument
    ka = abs(k)
    if (iand(ops, op_pot).ne.0 .and. .not.(ka.gt.0.0_dp)) return
    kd = ka*max(ft%dm, fs%dm)
    if (order.le.0 .and. kd.gt.kd_max) return
    call pm_cclassify(ft, fs, kind, r)
    n = order
    fast = order.eq.-1 .and. kd.lt.fast_kd
    if (iand(ops, pm_op_k).ne.0) i4k(1:ft%nbf, 1:fs%nbf) = 0
    if (iand(ops, pm_op_nk).ne.0) i4nk(1:ft%nbf, 1:fs%nbf) = 0
    if (kind.eq.pm_ckind_near) then
      nrem = n
      nf = merge(max(n, near_farn), 0, n.gt.0)
      if (n.le.0) call pm_cnear_order(ft, fs, r, kd, fast, n, nrem)
      call near_blocks(ft, fs, k, ops, n, nrem, nf, near_far, zl, znl, zk, znk, status)
      return
    else if (kind.eq.pm_ckind_far) then
      if (fast) then
        d = pm_cfast_far(r, kd, ft%p)
      else
        d = pm_cfar_degree(r, kd, ft%p, ft%rot .or. fs%rot)
        if (max(sagitta_q(ft), sagitta_q(fs)).gt.far_q) &
             d = far_l(min(size(far_l), count(far_l.le.d) + far_up))
      end if
      n = max(n, 0)
      call far_blocks(ft, fs, k, ops, n, d, rule_lanes(n, d), zl, znl, zk, znk)
    else
      nt = n
      if (fast) then
        nt = pm_cfast_touch(ft, fs, kind)
      else if (n.le.0) then
        call pm_ctouch_order(ft, fs, kind, kd, nt)
      end if
      call touch_blocks(ft, fs, kind, k, ops, nt, zl, znl, zk, znk)
      if (kind.eq.pm_ckind_self .and. iand(ops, op_curl).ne.0) &
           call identity_terms(ft, fs, ops, i4k, i4nk)
    end if
    status = pm_status_ok

! Finished
    return
  end subroutine pm_ctested_pair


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

! Finished
    return
  end function low_case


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
    if (fast) n = fast_near(ip)
    if (fast) nrem = fast_rem

! Finished
    return
  end subroutine pm_cnear_order


!=========================================================================================
! Vertex orders ot, os of a touching pair: shared vertices first, in the same sequence.

  pure subroutine local_orders(ft, fs, ot, os)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: ft, fs
    integer, intent(out) :: ot(3), os(3)

! Local variables
    integer :: i, j, n
    logical :: ut(3), us(3)

    n = 0
    ut = .false.
    us = .false.
    do i = 1, 3
      do j = 1, 3
        if (sum(abs(ft%v(:, i) - fs%v(:, j))).le.0.0_dp) then
          n = n + 1
          ot(n) = i
          os(n) = j
          ut(i) = .true.
          us(j) = .true.
        end if
      end do
    end do
    j = n
    do i = 1, 3
      if (.not.ut(i)) then
        n = n + 1
        ot(n) = i
      end if
      if (.not.us(i)) then
        j = j + 1
        os(j) = i
      end if
    end do

! Finished
    return
  end subroutine local_orders


!=========================================================================================
! Own reference point of the local point l in the frame of vertex order o.

  pure function own_point(o, l) result(u)
    implicit none

! Parameters
    integer, intent(in) :: o(3)
    real(dp), intent(in) :: l(2)
    real(dp) :: u(2)

! Local variables
    real(dp) :: b(3)

    b(o(1)) = 1 - l(1) - l(2)
    b(o(2)) = l(1)
    b(o(3)) = l(2)
    u = b(2:3)

! Finished
    return
  end function own_point


!=========================================================================================
! Point y and weights at the own point u: w (4, nbf) = J fh, dh (rotated: of n x f);
! wn (3, nbf) = n x J fh.

  pure subroutine point_weights(fam, u, y, w, wn)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: fam
    real(dp), intent(in) :: u(2)
    real(dp), intent(out) :: y(3), w(:, :), wn(:, :)

! Local variables
    real(dp) :: sh(ms), j1(3), j2(3), nn(3), f(2), rw(pm_max_bf, 4)
    integer :: a, m, st

    m = (fam%p + 1)*(fam%p + 2)/2
    call pm_cpoint(fam%c, u(1), u(2), y, j1, j2)
    call pm_shape_eval(fam%p, [1 - u(1) - u(2), u(1), u(2)], sh, st)
    nn = cross3(j1, j2)
    nn = nn/norm2(nn)
    if (fam%rot) then
      call pm_crot_weights(fam%c, fam%p, 4*((fam%nbf + 3)/4), fam%fm, u, rw)
      w(1:4, 1:fam%nbf) = transpose(rw(1:fam%nbf, :))
    end if
    do a = 1, fam%nbf
      if (.not.fam%rot) then
        f = matmul(fam%fh(:, 1:m, a), sh(1:m))
        w(1:3, a) = f(1)*j1 + f(2)*j2
        w(4, a) = dot_product(fam%dh(1:m, a), sh(1:m))
      end if
      wn(:, a) = cross3(nn, w(1:3, a))
    end do

! Finished
    return
  end subroutine point_weights


!=========================================================================================
! Sinh map of the Gauss rule g, gw on [0, 1] for a kernel nearly singular where
! |a + e b| is least: e = t0 + h sinh(s), t0 that point in [0, 1], h >= h_min to the root.

  pure subroutine line_rule(a, b, n, g, gw)
    implicit none

! Parameters
    real(dp), intent(in) :: a(3), b(3)
    integer, value :: n
    real(dp), intent(inout) :: g(:), gw(:)

! Local variables
    real(dp), parameter :: h_min = 1.0e-6_dp
    real(dp) :: bb, t0, tc, h, sa, sb, s
    integer :: i

    bb = dot_product(b, b)
    if (.not.(bb.gt.0.0_dp)) return
    t0 = -dot_product(a, b)/bb
    h = max(dot_product(a, a)/bb - t0*t0, 0.0_dp)
    tc = min(max(t0, 0.0_dp), 1.0_dp)
    h = max(sqrt(h + (t0 - tc)**2), h_min)
    t0 = tc
    sa = asinh(-t0/h)
    sb = asinh((1 - t0)/h)
    do i = 1, n
      s = sa + (sb - sa)*g(i)
      g(i) = t0 + h*sinh(s)
      gw(i) = gw(i)*(sb - sa)*h*cosh(s)
    end do

! Finished
    return
  end subroutine line_rule


!=========================================================================================
! line_rule of a direction variable: local point p + e q of fam (vertex order o).

  pure subroutine direction_rule(fam, o, p, q, n, g, gw)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: fam
    integer, intent(in) :: o(3)
    real(dp), intent(in) :: p(2), q(2)
    integer, value :: n
    real(dp), intent(inout) :: g(:), gw(:)

! Local variables
    real(dp) :: t(3, 2)

    t(:, 1) = fam%v(:, o(2)) - fam%v(:, o(1))
    t(:, 2) = fam%v(:, o(3)) - fam%v(:, o(1))
    call line_rule(p(1)*t(:, 1) + p(2)*t(:, 2), q(1)*t(:, 1) + q(2)*t(:, 2), n, g, gw)

! Finished
    return
  end subroutine direction_rule


!=========================================================================================
! line_rule of the ratio e2 of a vertex pair, x = xi dx(e1) in fx, y = xi e2 dy(e3) in fy:
! R = 0 at e2 = |dx| / |dy| e^(+-i angle), so t0 = 0, h = 2 min |dx| / max |dy|.

  pure subroutine ratio_rule(fx, ox, fy, oy, n, g, gw)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: fx, fy
    integer, intent(in) :: ox(3), oy(3)
    integer, value :: n
    real(dp), intent(inout) :: g(:), gw(:)

    call line_rule([ratio_h(fx, ox, fy, oy), 0.0_dp, 0.0_dp], [0.0_dp, 1.0_dp, 0.0_dp], &
         n, g, gw)

! Finished
    return
  end subroutine ratio_rule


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


!=========================================================================================
! Edge pair, region ir: x - y = xi e1 (c + u a + v b), (u, v) on the square (region 1) or
! the triangle v <= u.  Triangles from the apex (nearest point to the foot of 0) to each
! side, line_rule along side (nth) and ray (nrh).  Rows: e2, e3, w (nrh, nrow <= 4 nth).

  pure subroutine edge_rule(ft, fs, ot, os, ir, nth, nrh, e2, e3, w, nrow)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: ft, fs
    integer, intent(in) :: ot(3), os(3)
    integer, value :: ir, nth, nrh
    real(dp), intent(out) :: e2(:, :), e3(:, :), w(:, :)
    integer, intent(out) :: nrow

! Local variables
    real(dp), parameter :: sq(2, 4) = reshape([0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 1.0_dp, &
         1.0_dp, 0.0_dp, 1.0_dp], [2, 4])
    real(dp) :: t1(3), t2(3), tp(3), c(3), a(3), b(3), poly(2, 4), f(2), apex(2), q(2)
    real(dp) :: gaa, gab, gbb, det, d2, best, s, p1(2), p2(2), jd, da(3), dir(2), e(3)
    real(dp) :: gt(pm_gauss_max_n), wt(pm_gauss_max_n), gr(pm_gauss_max_n)
    real(dp) :: wr(pm_gauss_max_n), u, v
    integer :: np, l, it, i, st
    logical :: inside

    t1 = ft%v(:, ot(2)) - ft%v(:, ot(1))
    t2 = ft%v(:, ot(3)) - ft%v(:, ot(1))
    tp = fs%v(:, os(3)) - fs%v(:, os(1))
    select case (ir)
    case (1)
      c = t1 - tp
      a = tp
      b = t2 - t1
    case (2)
      c = t2 - t1
      a = t1 - tp
      b = tp
    case (3)
      c = t2 - t1
      a = -t2
      b = t1 - tp
    case (4)
      c = t1 - tp
      a = t2 - t1
      b = -t2
    case default
      c = t2 - t1
      a = t1 - tp
      b = -t2
    end select
    np = merge(4, 3, ir.eq.1)
    poly = sq
    if (ir.ne.1) poly(:, 3) = [1.0_dp, 1.0_dp]
    ! Foot of 0 on the plane of D (parallel a, b: centroid).
    gaa = dot_product(a, a)
    gab = dot_product(a, b)
    gbb = dot_product(b, b)
    det = gaa*gbb - gab*gab
    f = sum(poly(:, 1:np), 2)/np
    if (det.gt.1.0e-12_dp*gaa*gbb) then
      f(1) = (-dot_product(a, c)*gbb + dot_product(b, c)*gab)/det
      f(2) = (-dot_product(b, c)*gaa + dot_product(a, c)*gab)/det
    end if
    ! Apex: f, or the nearest point on the sides.
    inside = .true.
    best = huge(best)
    apex = f
    do l = 1, np
      p1 = poly(:, l)
      p2 = poly(:, mod(l, np) + 1)
      if ((p2(1) - p1(1))*(f(2) - p1(2)) - (p2(2) - p1(2))*(f(1) - p1(1)).lt.0) &
           inside = .false.
      s = min(max(dot_product(f - p1, p2 - p1)/dot_product(p2 - p1, p2 - p1), 0.0_dp), &
           1.0_dp)
      q = p1 + s*(p2 - p1)
      d2 = sum((f - q)**2)
      if (d2.lt.best) then
        best = d2
        apex = q
      end if
    end do
    if (inside) apex = f
    da = c + apex(1)*a + apex(2)*b
    nrow = 0
    do l = 1, np
      p1 = poly(:, l)
      p2 = poly(:, mod(l, np) + 1)
      jd = abs((p1(1) - apex(1))*(p2(2) - apex(2)) - (p1(2) - apex(2))*(p2(1) - apex(1)))
      if (jd.lt.1.0e-12_dp) cycle
      call pm_gauss_1d(nth, gt, wt, st)
      call line_rule(c + p1(1)*a + p1(2)*b, (p2(1) - p1(1))*a + (p2(2) - p1(2))*b, nth, &
           gt, wt)
      do it = 1, nth
        nrow = nrow + 1
        dir = p1 + gt(it)*(p2 - p1) - apex
        e = dir(1)*a + dir(2)*b
        call pm_gauss_1d(nrh, gr, wr, st)
        call line_rule(da, e, nrh, gr, wr)
        do i = 1, nrh
          u = apex(1) + gr(i)*dir(1)
          v = apex(2) + gr(i)*dir(2)
          e2(i, nrow) = u
          e3(i, nrow) = merge(v, v/u, ir.eq.1)
          w(i, nrow) = wt(it)*wr(i)*gr(i)*jd/merge(1.0_dp, u, ir.eq.1)
        end do
      end do
    end do

! Finished
    return
  end subroutine edge_rule


!=========================================================================================
! Touching blocks by the relative rules, nn points per cube dimension (eq:cv-touch).  Self
! nL: mean at (x, y) and (y, x) (eq:cv-pv).  fixed_block where fix_side, else free_block.
! Self pair with one family: L, K of regions 1 to 3 plus the transpose.
! The last complex step rounds by the clone that the compiler makes (FMA form): keep the
! routine in the module of pm_ctested_pair.

  pure subroutine touch_blocks(ft, fs, kind, k, ops, nn, zl, znl, zk, znk)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: ft, fs
    complex(dp), value :: k
    integer, value :: kind, ops
    integer, intent(in) :: nn(4)
    complex(dp), intent(inout) :: zl(:, :), znl(:, :), zk(:, :), znk(:, :)

! Local variables
    integer, parameter :: mb = pm_max_bf, mg = pm_gauss_max_n, tr_b(3) = [1, 2, 5]
    real(dp), parameter :: pl(2, 3) = reshape([-1.0_dp, 1.0_dp, 1.0_dp, 0.0_dp, -1.0_dp, &
         1.0_dp], [2, 3])
    real(dp), parameter :: ql(2, 3) = reshape([1.0_dp, 0.0_dp, -1.0_dp, 1.0_dp, 0.0_dp, &
         -1.0_dp], [2, 3])
    real(dp) :: g(mg, 4), gw(mg, 4), g2(mg), gw2(mg), g3(mg), gw3(mg), g4(mg), gw4(mg)
    real(dp) :: e2r(nn(4), 4*nn(3)), e3r(nn(4), 4*nn(3)), w23(nn(4), 4*nn(3))
    real(dp) :: wr(ms, ms, nw), wi(ms, ms, nw)
    real(dp) :: tt(mb, ms, 4), ts(mb, ms, 3), sr(mb, mb, 6), si(mb, mb, 6)
    real(dp) :: hr(mb, ms), hi(mb, ms)
    complex(dp) :: s(mb, mb, 6), ik
    integer :: ot(3), os(3), ir, i1, i2, i3, nbt, nbs, nt4, st, n, nrow, m, opr, c, b
    integer :: l, mt, j, is
    logical :: tr

    nbt = ft%nbf
    nbs = fs%nbf
    nt4 = 4*((nbt + 3)/4)
    ik = cmplx(0.0_dp, 1.0_dp, dp)*k
    do i1 = 1, 4
      call pm_gauss_1d(nn(i1), g(:, i1), gw(:, i1), st)
    end do
    n = nn(4)
    call local_orders(ft, fs, ot, os)
    m = (ft%p + 1)*(ft%p + 2)/2
    ! Shape tables in function lanes: test fh, dh (rotated: fh, fm); source fh, dh
    ! (rotated: fm).
    tt = 0
    ts = 0
    do b = 1, nbt
      tt(b, 1:m, 1) = ft%fh(1, 1:m, b)
      tt(b, 1:m, 2) = ft%fh(2, 1:m, b)
      if (ft%rot) then
        tt(b, 1:m, 3:4) = ft%fm(b, 1:m, 1:2)
      else
        tt(b, 1:m, 3) = ft%dh(1:m, b)
      end if
    end do
    do b = 1, nbs
      if (fs%rot) then
        ts(b, 1:m, 1:2) = fs%fm(b, 1:m, 1:2)
      else
        ts(b, 1:m, 1) = fs%fh(1, 1:m, b)
        ts(b, 1:m, 2) = fs%fh(2, 1:m, b)
        ts(b, 1:m, 3) = fs%dh(1:m, b)
      end if
    end do
    tr = kind.eq.pm_ckind_self .and. .not.(ft%rot .or. fs%rot) .and. nbt.eq.nbs
    if (tr) tr = all(abs(ft%c - fs%c).le.0.0_dp) .and. &
         all(abs(tt(:, :, 1:3) - ts).le.0.0_dp)
    wr(1:m, 1:m, :) = 0
    wi(1:m, 1:m, :) = 0
    do ir = 1, regions(kind)
      opr = ops
      if (tr .and. ir.gt.3) opr = iand(ops, op_n)
      if (opr.eq.0) cycle
      ! Sinh direction rules.  Self: x - y = xi e1 e2 (p + e3 q).  Vertex: x = xi (1 - e,
      ! e), y = xi e2 (1 - e', e'), (e, e') = (e1, e3), region 2 (e3, e1).
      g2 = g(:, 2)
      gw2 = gw(:, 2)
      g3 = g(:, 3)
      gw3 = gw(:, 3)
      g4 = g(:, 4)
      gw4 = gw(:, 4)
      if (kind.eq.pm_ckind_self) then
        i1 = ir - merge(3, 0, ir.gt.3)
        call direction_rule(ft, ot, pl(:, i1), ql(:, i1), n, g4, gw4)
      else if (kind.eq.pm_ckind_vertex .and. ir.eq.1) then
        call direction_rule(ft, ot, pl(:, 2), ql(:, 2), nn(2), g2, gw2)
        call direction_rule(fs, os, pl(:, 2), ql(:, 2), n, g4, gw4)
        call ratio_rule(ft, ot, fs, os, nn(3), g3, gw3)
      else if (kind.eq.pm_ckind_vertex) then
        call direction_rule(fs, os, pl(:, 2), ql(:, 2), nn(2), g2, gw2)
        call direction_rule(ft, ot, pl(:, 2), ql(:, 2), n, g4, gw4)
        call ratio_rule(fs, os, ft, ot, nn(3), g3, gw3)
      end if
      ! Rows of n points in (e2, e3).
      if (kind.eq.pm_ckind_edge) then
        call edge_rule(ft, fs, ot, os, ir, nn(3), n, e2r, e3r, w23, nrow)
      else
        nrow = nn(3)
        do i3 = 1, nrow
          e2r(:, i3) = g3(i3)
          e3r(:, i3) = g4(1:n)
          w23(:, i3) = gw3(i3)*gw4(1:n)
        end do
      end if
      do i1 = 1, nn(1)
        if (fix_side(ir, kind).ne.0) then
          call fixed_block(ft, fs, ot, os, kind, ir, fix_side(ir, kind), k, opr, &
               g(i1, 1), nn(2), g2, gw(i1, 1)*gw2(1:nn(2)), n, nrow, e2r, e3r, w23, wr, &
               wi)
          cycle
        end if
        do i2 = 1, nn(2)
          call free_block(ft, fs, ot, os, kind, ir, k, opr, g(i1, 1), g2(i2), &
               gw(i1, 1)*gw2(i2), n, nrow, e2r, e3r, w23, wr, wi)
        end do
      end do
    end do

    sr(1:nt4, 1:nbs, :) = 0
    si(1:nt4, 1:nbs, :) = 0
    ! Both sides from W (mt, ms, c).
    do c = 1, nw
      j = w_b(c)
      if (iand(ops, b_op(j)).eq.0 .or. (w_q(c).eq.2 .and. .not.fs%rot) .or. &
           (w_t(c).eq.4 .and. .not.ft%rot)) cycle
      is = w_s(c)
      if (is.eq.0) is = merge(w_q(c), 3, fs%rot)
      hr(1:nt4, 1:m) = 0
      hi(1:nt4, 1:m) = 0
      do l = 1, m
        do mt = 1, m
          hr(1:nt4, l) = hr(1:nt4, l) + tt(1:nt4, mt, w_t(c))*wr(mt, l, c)
          hi(1:nt4, l) = hi(1:nt4, l) + tt(1:nt4, mt, w_t(c))*wi(mt, l, c)
        end do
      end do
      do b = 1, nbs
        do l = 1, m
          sr(1:nt4, b, j) = sr(1:nt4, b, j) + ts(b, l, is)*hr(1:nt4, l)
          si(1:nt4, b, j) = si(1:nt4, b, j) + ts(b, l, is)*hi(1:nt4, l)
        end do
      end do
    end do
    s(1:nbt, 1:nbs, :) = cmplx(sr(1:nbt, 1:nbs, :), si(1:nbt, 1:nbs, :), dp)
    if (tr) then
      do l = 1, 3
        j = tr_b(l)
        s(1:nbt, 1:nbs, j) = s(1:nbt, 1:nbs, j) + transpose(s(1:nbt, 1:nbs, j))
      end do
    end if
    if (iand(ops, pm_op_l).ne.0) zl(1:nbt, 1:nbs) = -ik*(s(1:nbt, 1:nbs, 1) - &
         s(1:nbt, 1:nbs, 2)/k**2)
    if (iand(ops, pm_op_nl).ne.0) znl(1:nbt, 1:nbs) = -ik*(s(1:nbt, 1:nbs, 3) - &
         s(1:nbt, 1:nbs, 4)/k**2)
    if (iand(ops, pm_op_k).ne.0) zk(1:nbt, 1:nbs) = -s(1:nbt, 1:nbs, 5)
    if (iand(ops, pm_op_nk).ne.0) znk(1:nbt, 1:nbs) = -s(1:nbt, 1:nbs, 6)

! Finished
    return
  end subroutine touch_blocks


!=========================================================================================
! W (mt, ms, c) of region ir at xi and each e1 (weights wo), side fix (1 test, 2 source)
! constant on a row (self) or on all rows.  Kernel factors summed in the shapes of the
! other side, the fixed side once.  Vertex: other side kept per row from the first e1.
! Self nL: mirror term at (y, x) (eq:cv-pv).

  pure subroutine fixed_block(ft, fs, ot, os, kind, ir, fix, k, ops, xi, ne, e1, wo, n, &
       nrow, e2r, e3r, w23, wr, wi)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: ft, fs
    integer, intent(in) :: ot(3), os(3)
    integer, value :: kind, ir, fix, ops, ne, n, nrow
    complex(dp), value :: k
    real(dp), value :: xi
    real(dp), intent(in) :: e1(:), wo(:), e2r(:, :), e3r(:, :), w23(:, :)
    real(dp), intent(inout) :: wr(ms, ms, nw), wi(ms, ms, nw)

! Local variables
    integer, parameter :: mg = pm_gauss_max_n
    real(dp) :: e2(mg), e3(mg), xl(mg, 2), yl(mg, 2), wq(mg), u(mg, 2), r(mg), er(mg)
    real(dp) :: ei(mg), gr(mg), gi(mg), kr(mg), ki(mg), dd(mg, 3), xp(mg, 3), yp(mg, 3)
    real(dp) :: pm(mg, 3), tj(mg, 3, 2), tv(mg, 3, 2), sb(mg, 3, 2), jw(mg, 3, 2)
    real(dp) :: vm(mg, 3, 2), sbm(mg, 3, 2), sht(mg, ms), shm(mg, ms), ph(mg, ms, 3)
    real(dp) :: phm(mg, ms, 3), tk(mg, 3, 2), tn(mg, 3, 2), fvt(mg, 40), fmt(mg, 4)
    real(dp) :: fv(40, mg), fm(4, mg), av(12, 40), ad(8, ms, 2)
    real(dp) :: am(4, ms, 2), qd(mg, ms, 2), aq(2, ms, 2), f, cf, ri, a1
    real(dp) :: pt(12, mg), s4(4)
    real(dp) :: cp(4*((n + 3)/4), 3, merge(nrow, 0, kind.eq.pm_ckind_vertex))
    real(dp) :: cj(4*((n + 3)/4), 3, 2, merge(nrow, 0, kind.eq.pm_ckind_vertex))
    real(dp) :: cv(4*((n + 3)/4), 3, 2, merge(nrow, 0, kind.eq.pm_ckind_vertex))
    real(dp) :: ch(4*((n + 3)/4), (ft%p + 1)*(ft%p + 2)/2, merge(3, 1, (fix.eq.1 .and. &
         fs%rot) .or. (fix.eq.2 .and. ft%rot)), merge(nrow, 0, kind.eq.pm_ckind_vertex))
    integer :: act(4), dq(2), na, nlv, nlt, nlj, n4, nq, nh, m, i, i3, a, c, l, q, cw, lr
    integer :: ie, it, tq
    logical :: wl, wnl, wv, mirror, first, last, joint, keep, side, idle(40)

    m = (ft%p + 1)*(ft%p + 2)/2
    n4 = 4*((n + 3)/4)
    nq = merge(2, 1, fs%rot)
    dq = merge([2, 3], [1, 1], fs%rot)
    keep = kind.eq.pm_ckind_vertex .and. ne.gt.1
    nh = merge(3, 1, fix.eq.1 .and. fs%rot)
    wl = iand(ops, pm_op_l).ne.0
    wnl = iand(ops, pm_op_nl).ne.0
    wv = iand(ops, op_n).ne.0
    mirror = wnl .and. kind.eq.pm_ckind_self
    cf = merge(0.5_dp, 1.0_dp, mirror)
    ! Lanes: 4 real, 4 imaginary vector comps per operator; then divergence comps.
    na = 0
    do c = 1, 4
      if (btest(ops, c - 1)) then
        na = na + 1
        act(na) = c
      end if
    end do
    nlv = 8*na
    ! joint: divergence comps on the shapes of the vector comps.
    nlt = nlv + merge(8, 0, iand(ops, op_pot).ne.0)
    joint = fix.eq.2 .or. .not.fs%rot
    nlj = merge(nlt, nlv, joint)
    pt(m + 1:, 1:n) = 0
    ! Divergence lanes in use: L 1, 5; nL 2, 3, 6, 7.  side: sums that need fv, fm.
    idle(1:nlv) = .false.
    idle(nlv + 1:nlv + 8) = [.not.wl, .not.wnl, .not.wnl, .true., .not.wl, .not.wnl, &
         .not.wnl, .true.]
    side = mirror .or. nlj.lt.nlt .or. (ft%rot .and. wl .and. fix.eq.2)
    fvt(:, nlv + 1:nlv + 8) = 0
    fmt = 0
    do it = 0, ne*nrow - 1
      ie = 1 + it/nrow
      i3 = 1 + mod(it, nrow)
      first = kind.eq.pm_ckind_self .or. i3.eq.1
      last = kind.eq.pm_ckind_self .or. i3.eq.nrow
      ! Row points; pad lanes repeat the last point with weight 0.
      e2(1:n) = e2r(1:n, i3)
      e3(1:n) = e3r(1:n, i3)
      e2(n + 1:n4) = e2(n)
      e3(n + 1:n4) = e3(n)
      call strip_local(kind, ir, xi, e1(ie), n4, e2, e3, xl, yl, wq)
      wq(1:n) = wq(1:n)*wo(ie)*w23(1:n, i3)
      wq(n + 1:n4) = 0
      if (first) then
        ! Fixed side at lane 1, copied to all lanes.
        if (fix.eq.1) then
          call lane_points(ft, ot, 1, xl, u, xp, tj)
          call lane_shapes(ft%p, 1, u, sht)
          call lane_test(ft, 1, u, wv, tj, tv, qd)
          do i = 2, n4
            xp(i, :) = xp(1, :)
            tj(i, :, :) = tj(1, :, :)
            if (wv) tv(i, :, :) = tv(1, :, :)
          end do
          if (mirror) then
            call lane_points(fs, os, 1, xl, u, pm, jw)
            call lane_source(fs, 1, u, jw, phm, sbm)
          end if
        else
          call lane_points(fs, os, 1, yl, u, yp, jw)
          call lane_source(fs, 1, u, jw, ph, sb)
          do i = 2, n4
            yp(i, :) = yp(1, :)
            sb(i, :, :) = sb(1, :, :)
          end do
          if (mirror) then
            call lane_points(ft, ot, 1, yl, u, pm, jw)
            call lane_shapes(ft%p, 1, u, shm)
            if (ft%rot) then
              vm(1, :, :) = -jw(1, :, :)
            else
              call lane_turn(1, jw, vm)
            end if
            do i = 2, n4
              vm(i, :, :) = vm(1, :, :)
            end do
          end if
        end if
        av(:, 1:nlt) = 0
        ad(:, 1:m, :) = 0
        am(:, 1:m, :) = 0
        aq(:, 1:m, :) = 0
      end if
      ! Other side (kept rows: from the first e1).
      if (keep .and. ie.gt.1 .and. fix.eq.1) then
        yp(1:n4, :) = cp(:, :, i3)
        sb(1:n4, :, :) = cj(:, :, :, i3)
        ph(1:n4, 1:m, 1:nh) = ch(:, :, :, i3)
      else if (keep .and. ie.gt.1) then
        xp(1:n4, :) = cp(:, :, i3)
        tj(1:n4, :, :) = cj(:, :, :, i3)
        sht(1:n4, 1:m) = ch(:, :, 1, i3)
        if (ft%rot) qd(1:n4, 1:m, :) = ch(:, :, 2:3, i3)
        if (wv) tv(1:n4, :, :) = cv(:, :, :, i3)
      else if (fix.eq.1) then
        call lane_points(fs, os, n4, yl, u, yp, jw)
        call lane_source(fs, n4, u, jw, ph, sb)
        if (mirror) then
          call lane_points(ft, ot, n4, yl, u, pm, jw)
          call lane_shapes(ft%p, n4, u, shm)
          if (ft%rot) then
            vm(1:n4, :, :) = -jw(1:n4, :, :)
          else
            call lane_turn(n4, jw, vm)
          end if
        end if
      else
        call lane_points(ft, ot, n4, xl, u, xp, tj)
        call lane_shapes(ft%p, n4, u, sht)
        call lane_test(ft, n4, u, wv, tj, tv, qd)
        if (mirror) then
          call lane_points(fs, os, n4, xl, u, pm, jw)
          call lane_source(fs, n4, u, jw, phm, sbm)
        end if
      end if
      if (keep .and. ie.eq.1 .and. fix.eq.1) then
        cp(:, :, i3) = yp(1:n4, :)
        cj(:, :, :, i3) = sb(1:n4, :, :)
        ch(:, :, :, i3) = ph(1:n4, 1:m, 1:nh)
      else if (keep .and. ie.eq.1) then
        cp(:, :, i3) = xp(1:n4, :)
        cj(:, :, :, i3) = tj(1:n4, :, :)
        ch(:, :, 1, i3) = sht(1:n4, 1:m)
        if (ft%rot) ch(:, :, 2:3, i3) = qd(1:n4, 1:m, :)
        if (wv) cv(:, :, :, i3) = tv(1:n4, :, :)
      end if
      ! Weighted g and kappa = (ik r - 1) g / r^2.
      do i = 1, n4
        dd(i, :) = yp(i, :) - xp(i, :)
        r(i) = sqrt(dd(i, 1)**2 + dd(i, 2)**2 + dd(i, 3)**2)
      end do
      call pm_eik(k, r, n4, er, ei)
      do i = 1, n4
        ri = 1/r(i)
        gr(i) = wq(i)*er(i)*ri/pi4
        gi(i) = wq(i)*ei(i)*ri/pi4
        a1 = -aimag(k)*r(i) - 1
        kr(i) = (a1*gr(i) - real(k)*r(i)*gi(i))*ri*ri
        ki(i) = (a1*gi(i) + real(k)*r(i)*gr(i))*ri*ri
      end do
      ! Factors: vector comp i + 2 (j - 1) = test j_i, v_i, j_i x d or v_i x d (L, nL, K,
      ! nK) against source sb_j; divergence L 1, nL 2, 3; real 1:4, imaginary 5:8.
      if (iand(ops, pm_op_k).ne.0) call lane_cross(n4, tj, dd, tk)
      if (iand(ops, pm_op_nk).ne.0) call lane_cross(n4, tv, dd, tn)
      do a = 1, na
        lr = 8*(a - 1)
        select case (act(a))
        case (1)
          call lane_factors(n4, tj, sb, gr, gi, fvt(:, lr + 1:lr + 8))
        case (2)
          call lane_factors(n4, tv, sb, gr, gi, fvt(:, lr + 1:lr + 8))
        case (3)
          call lane_factors(n4, tk, sb, kr, ki, fvt(:, lr + 1:lr + 8))
        case default
          call lane_factors(n4, tn, sb, kr, ki, fvt(:, lr + 1:lr + 8))
        end select
      end do
      if (wl) then
        fvt(1:n4, nlv + 1) = gr(1:n4)
        fvt(1:n4, nlv + 5) = gi(1:n4)
      end if
      do c = 1, merge(2, 0, wnl)
        do i = 1, n4
          f = cf*(tv(i, 1, c)*dd(i, 1) + tv(i, 2, c)*dd(i, 2) + tv(i, 3, c)*dd(i, 3))
          fvt(i, nlv + 1 + c) = kr(i)*f
          fvt(i, nlv + 5 + c) = ki(i)*f
        end do
        do i = 1, merge(n4, 0, mirror)
          f = -0.5_dp*(vm(i, 1, c)*dd(i, 1) + vm(i, 2, c)*dd(i, 2) + vm(i, 3, c)*dd(i, 3))
          fmt(i, c) = kr(i)*f
          fmt(i, 2 + c) = ki(i)*f
        end do
      end do
      do i = 1, merge(n, 0, side)
        fv(1:nlt, i) = fvt(i, 1:nlt)
        fm(:, i) = fmt(i, :)
      end do
      ! Sums av (shape, lane) on the shapes of the varying side.
      if (fix.eq.1) then
        pt(1:m, 1:n) = transpose(ph(1:n, 1:m, 1))
      else
        pt(1:m, 1:n) = transpose(sht(1:n, 1:m))
      end if
      do c = 1, merge(nlj, nlt, fix.eq.1)
        if (idle(c)) cycle
        do l = 1, m, 4
          s4 = av(l:l + 3, c)
          do i = 1, n
            s4 = s4 + fvt(i, c)*pt(l:l + 3, i)
          end do
          av(l:l + 3, c) = s4
        end do
      end do
      if (fix.eq.1) then
        do q = 1, merge(nq, 0, nlj.lt.nlt)
          do l = 1, m
            do i = 1, n
              ad(:, l, q) = ad(:, l, q) + ph(i, l, dq(q))*fv(nlv + 1:nlv + 8, i)
            end do
          end do
        end do
        do l = 1, merge(m, 0, mirror)
          do i = 1, n
            am(:, l, 1) = am(:, l, 1) + shm(i, l)*fm(:, i)
          end do
        end do
      else
        do tq = 1, merge(2, 0, ft%rot .and. wl)
          do l = 1, m
            do i = 1, n
              aq(1, l, tq) = aq(1, l, tq) + qd(i, l, tq)*fv(nlv + 1, i)
              aq(2, l, tq) = aq(2, l, tq) + qd(i, l, tq)*fv(nlv + 5, i)
            end do
          end do
        end do
        do q = 1, merge(nq, 0, mirror)
          do l = 1, m
            do i = 1, n
              am(:, l, q) = am(:, l, q) + phm(i, l, dq(q))*fm(:, i)
            end do
          end do
        end do
      end if
      if (.not.last) cycle
      if (joint .and. nlt.gt.nlv) ad(:, 1:m, 1) = transpose(av(1:m, nlv + 1:nlv + 8))
      ! W (mt, ms, c) += fixed-side shapes times the sums.
      do a = 1, na
        do c = 1, 4
          cw = 4*(act(a) - 1) + c
          lr = 8*(a - 1) + c
          do l = 1, m
            if (fix.eq.1) then
              wr(1:m, l, cw) = wr(1:m, l, cw) + sht(1, 1:m)*av(l, lr)
              wi(1:m, l, cw) = wi(1:m, l, cw) + sht(1, 1:m)*av(l, lr + 4)
            else
              wr(1:m, l, cw) = wr(1:m, l, cw) + av(1:m, lr)*ph(1, l, 1)
              wi(1:m, l, cw) = wi(1:m, l, cw) + av(1:m, lr + 4)*ph(1, l, 1)
            end if
          end do
        end do
      end do
      do q = 1, nq
        do c = merge(1, 2, wl), merge(3, 1, wnl)
          if (c.eq.1 .and. ft%rot) then
            ! Rotated test divergence: shapes qd (tq) on table 2 + tq.
            do tq = 1, 2
              cw = merge(c_div + 1 + 3*(q - 1), c_div2 + q, tq.eq.1)
              do l = 1, m
                if (fix.eq.1) then
                  wr(1:m, l, cw) = wr(1:m, l, cw) + qd(1, 1:m, tq)*ad(1, l, q)
                  wi(1:m, l, cw) = wi(1:m, l, cw) + qd(1, 1:m, tq)*ad(5, l, q)
                else
                  wr(1:m, l, cw) = wr(1:m, l, cw) + aq(1, 1:m, tq)*ph(1, l, dq(q))
                  wi(1:m, l, cw) = wi(1:m, l, cw) + aq(2, 1:m, tq)*ph(1, l, dq(q))
                end if
              end do
            end do
            cycle
          end if
          cw = c_div + 3*(q - 1) + c
          do l = 1, m
            if (fix.eq.1) then
              wr(1:m, l, cw) = wr(1:m, l, cw) + sht(1, 1:m)*ad(c, l, q)
              wi(1:m, l, cw) = wi(1:m, l, cw) + sht(1, 1:m)*ad(4 + c, l, q)
            else
              wr(1:m, l, cw) = wr(1:m, l, cw) + ad(c, 1:m, 1)*ph(1, l, dq(q))
              wi(1:m, l, cw) = wi(1:m, l, cw) + ad(4 + c, 1:m, 1)*ph(1, l, dq(q))
            end if
          end do
        end do
        do c = 1, merge(2, 0, mirror)
          cw = c_div + 1 + 3*(q - 1) + c
          do l = 1, m
            if (fix.eq.1) then
              wr(1:m, l, cw) = wr(1:m, l, cw) + am(c, 1:m, 1)*phm(1, l, dq(q))
              wi(1:m, l, cw) = wi(1:m, l, cw) + am(2 + c, 1:m, 1)*phm(1, l, dq(q))
            else
              wr(1:m, l, cw) = wr(1:m, l, cw) + shm(1, 1:m)*am(c, l, q)
              wi(1:m, l, cw) = wi(1:m, l, cw) + shm(1, 1:m)*am(2 + c, l, q)
            end if
          end do
        end do
      end do
    end do

! Finished
    return
  end subroutine fixed_block


!=========================================================================================
! W (mt, ms, c) of edge region ir at (xi, e1), weight wo, no side constant: factors of the
! strip as fixed_block, both shapes per point.

  pure subroutine free_block(ft, fs, ot, os, kind, ir, k, ops, xi, e1, wo, n, nrow, e2r, &
       e3r, w23, wr, wi)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: ft, fs
    integer, intent(in) :: ot(3), os(3)
    integer, value :: kind, ir, ops, n, nrow
    complex(dp), value :: k
    real(dp), value :: xi, e1, wo
    real(dp), intent(in) :: e2r(:, :), e3r(:, :), w23(:, :)
    real(dp), intent(inout) :: wr(ms, ms, nw), wi(ms, ms, nw)

! Local variables
    integer, parameter :: mg = pm_gauss_max_n
    real(dp) :: e2(mg), e3(mg), xl(mg, 2), yl(mg, 2), wq(mg), u(mg, 2), r(mg), er(mg)
    real(dp) :: ei(mg), gr(mg), gi(mg), kr(mg), ki(mg), dd(mg, 3), xp(mg, 3), yp(mg, 3)
    real(dp) :: tj(mg, 3, 2), tv(mg, 3, 2), jw(mg, 3, 2), sb(mg, 3, 2), tk(mg, 3, 2)
    real(dp) :: sht(mg, ms), qd(mg, ms, 2), ph(mg, ms, 3), f(mg, 8), pt(12, mg, 3), ri, a1
    integer :: i, i3, c, l, m, n4, q, qs, b
    logical :: turn

    turn = iand(ops, op_n).ne.0
    m = (ft%p + 1)*(ft%p + 2)/2
    n4 = 4*((n + 3)/4)
    pt(m + 1:12, 1:n, :) = 0
    do i3 = 1, nrow
      ! Row points; pad lanes repeat the last point.
      e2(1:n) = e2r(1:n, i3)
      e3(1:n) = e3r(1:n, i3)
      e2(n + 1:n4) = e2(n)
      e3(n + 1:n4) = e3(n)
      call strip_local(kind, ir, xi, e1, n4, e2, e3, xl, yl, wq)
      wq(1:n) = wq(1:n)*wo*w23(1:n, i3)
      wq(n + 1:n4) = 0
      call lane_points(ft, ot, n4, xl, u, xp, tj)
      call lane_shapes(ft%p, n4, u, sht)
      call lane_test(ft, n4, u, turn, tj, tv, qd)
      call lane_points(fs, os, n4, yl, u, yp, jw)
      call lane_source(fs, n4, u, jw, ph, sb)
      do i = 1, n4
        dd(i, :) = yp(i, :) - xp(i, :)
        r(i) = sqrt(dd(i, 1)**2 + dd(i, 2)**2 + dd(i, 3)**2)
      end do
      call pm_eik(k, r, n4, er, ei)
      do i = 1, n4
        ri = 1/r(i)
        gr(i) = wq(i)*er(i)*ri/pi4
        gi(i) = wq(i)*ei(i)*ri/pi4
        a1 = -aimag(k)*r(i) - 1
        kr(i) = (a1*gr(i) - real(k)*r(i)*gi(i))*ri*ri
        ki(i) = (a1*gi(i) + real(k)*r(i)*gr(i))*ri*ri
      end do
      ! Test shapes per point: shapes, rotated divergence.
      do i = 1, n
        pt(1:m, i, 1) = sht(i, 1:m)
        if (ft%rot) pt(1:m, i, 2) = qd(i, 1:m, 1)
        if (ft%rot) pt(1:m, i, 3) = qd(i, 1:m, 2)
      end do
      ! Vector factors (as fixed_block): W 4 (b - 1) + c of operator b.
      do b = 1, 4
        if (.not.btest(ops, b - 1)) cycle
        select case (b)
        case (1)
          call lane_factors(n4, tj, sb, gr, gi, f)
        case (2)
          call lane_factors(n4, tv, sb, gr, gi, f)
        case (3)
          call lane_cross(n4, tj, dd, tk)
          call lane_factors(n4, tk, sb, kr, ki, f)
        case default
          call lane_cross(n4, tv, dd, tk)
          call lane_factors(n4, tk, sb, kr, ki, f)
        end select
        do c = 1, 4
          l = 4*(b - 1) + c
          call strip_sum(n, m, f(:, c), f(:, 4 + c), pt(:, :, 1), ph(:, :, 1), &
               wr(:, :, l), wi(:, :, l))
        end do
      end do
      ! Divergence factors: L g, nL kappa v_i . d.
      do q = 1, merge(2, 1, fs%rot)
        qs = merge(1 + q, 1, fs%rot)
        l = c_div + 1 + 3*(q - 1)
        if (iand(ops, pm_op_l).ne.0 .and. ft%rot) then
          call strip_sum(n, m, gr, gi, pt(:, :, 2), ph(:, :, qs), wr(:, :, l), &
               wi(:, :, l))
          call strip_sum(n, m, gr, gi, pt(:, :, 3), ph(:, :, qs), wr(:, :, c_div2 + q), &
               wi(:, :, c_div2 + q))
        else if (iand(ops, pm_op_l).ne.0) then
          call strip_sum(n, m, gr, gi, pt(:, :, 1), ph(:, :, qs), wr(:, :, l), &
               wi(:, :, l))
        end if
        do c = 1, merge(2, 0, iand(ops, pm_op_nl).ne.0)
          do i = 1, n
            a1 = tv(i, 1, c)*dd(i, 1) + tv(i, 2, c)*dd(i, 2) + tv(i, 3, c)*dd(i, 3)
            f(i, 1) = kr(i)*a1
            f(i, 2) = ki(i)*a1
          end do
          call strip_sum(n, m, f(:, 1), f(:, 2), pt(:, :, 1), ph(:, :, qs), &
               wr(:, :, l + c), wi(:, :, l + c))
        end do
      end do
    end do

! Finished
    return
  end subroutine free_block


!=========================================================================================
! wr, wi (mt, l) += sum_i (fr, fi) (i) pt (mt, i) ps (i, l), i = 1, n; m shapes a side, pt
! padded with 0 to 12.

  pure subroutine strip_sum(n, m, fr, fi, pt, ps, wr, wi)
    implicit none

! Parameters
    integer, value :: n, m
    real(dp), intent(in) :: fr(pm_gauss_max_n), fi(pm_gauss_max_n)
    real(dp), intent(in) :: pt(12, pm_gauss_max_n), ps(pm_gauss_max_n, ms)
    real(dp), intent(inout) :: wr(ms, ms), wi(ms, ms)

! Local variables
    real(dp) :: ar(12), ai(12), a, b
    integer :: i, l

    do l = 1, m
      ar = 0
      ai = 0
      select case (m)
      case (3)
        do i = 1, n
          a = fr(i)*ps(i, l)
          b = fi(i)*ps(i, l)
          ar(1:4) = ar(1:4) + a*pt(1:4, i)
          ai(1:4) = ai(1:4) + b*pt(1:4, i)
        end do
      case (6)
        do i = 1, n
          a = fr(i)*ps(i, l)
          b = fi(i)*ps(i, l)
          ar(1:8) = ar(1:8) + a*pt(1:8, i)
          ai(1:8) = ai(1:8) + b*pt(1:8, i)
        end do
      case default
        do i = 1, n
          a = fr(i)*ps(i, l)
          b = fi(i)*ps(i, l)
          ar = ar + a*pt(:, i)
          ai = ai + b*pt(:, i)
        end do
      end select
      wr(1:m, l) = wr(1:m, l) + ar(1:m)
      wi(1:m, l) = wi(1:m, l) + ai(1:m)
    end do

! Finished
    return
  end subroutine strip_sum


!=========================================================================================
! Local points x, y (lane, 2) and Jacobian jac of region ir of the relative rule of class
! kind (Sauter and Schwab) at the cube points (xi, e1, e2, e3).

  pure subroutine strip_local(kind, ir, xi, e1, n, e2, e3, x, y, jac)
    implicit none

! Parameters
    integer, value :: kind, ir, n
    real(dp), value :: xi, e1
    real(dp), intent(in) :: e2(pm_gauss_max_n), e3(pm_gauss_max_n)
    real(dp), intent(inout) :: x(pm_gauss_max_n, 2), y(pm_gauss_max_n, 2)
    real(dp), intent(inout) :: jac(pm_gauss_max_n)

! Local variables
    real(dp) :: a(pm_gauss_max_n, 2), b(pm_gauss_max_n, 2)
    integer :: i
    logical :: swap

    swap = .false.
    if (kind.eq.pm_ckind_self) then
      swap = ir.gt.3
      select case (ir - merge(3, 0, swap))
      case (1)
        do i = 1, n
          a(i, :) = [xi, xi*(1 - e1 + e1*e2(i))]
          b(i, :) = [xi*(1 - e1*e2(i)*e3(i)), xi*(1 - e1)]
        end do
      case (2)
        do i = 1, n
          a(i, :) = [xi, xi*e1*(1 - e2(i) + e2(i)*e3(i))]
          b(i, :) = [xi*(1 - e1*e2(i)), xi*e1*(1 - e2(i))]
        end do
      case default
        do i = 1, n
          a(i, :) = [xi*(1 - e1*e2(i)*e3(i)), xi*e1*(1 - e2(i)*e3(i))]
          b(i, :) = [xi, xi*e1*(1 - e2(i))]
        end do
      end select
      jac(1:n) = xi**3*e1**2*e2(1:n)
    else if (kind.eq.pm_ckind_edge) then
      select case (ir)
      case (1)
        do i = 1, n
          a(i, :) = [xi, xi*e1*e3(i)]
          b(i, :) = [xi*(1 - e1*e2(i)), xi*e1*(1 - e2(i))]
        end do
      case (2)
        do i = 1, n
          a(i, :) = [xi, xi*e1]
          b(i, :) = [xi*(1 - e1*e2(i)*e3(i)), xi*e1*e2(i)*(1 - e3(i))]
        end do
      case (3)
        do i = 1, n
          a(i, :) = [xi*(1 - e1*e2(i)), xi*e1*(1 - e2(i))]
          b(i, :) = [xi, xi*e1*e2(i)*e3(i)]
        end do
      case (4)
        do i = 1, n
          a(i, :) = [xi*(1 - e1*e2(i)*e3(i)), xi*e1*e2(i)*(1 - e3(i))]
          b(i, :) = [xi, xi*e1]
        end do
      case default
        do i = 1, n
          a(i, :) = [xi*(1 - e1*e2(i)*e3(i)), xi*e1*(1 - e2(i)*e3(i))]
          b(i, :) = [xi, xi*e1*e2(i)]
        end do
      end select
      if (ir.eq.1) then
        jac(1:n) = xi**3*e1**2
      else
        jac(1:n) = xi**3*e1**2*e2(1:n)
      end if
    else
      swap = ir.eq.2
      do i = 1, n
        a(i, :) = [xi, xi*e1]
        b(i, :) = [xi*e2(i), xi*e2(i)*e3(i)]
      end do
      jac(1:n) = xi**3*e2(1:n)
    end if
    if (swap) then
      x(1:n, 1) = b(1:n, 1) - b(1:n, 2)
      x(1:n, 2) = b(1:n, 2)
      y(1:n, 1) = a(1:n, 1) - a(1:n, 2)
      y(1:n, 2) = a(1:n, 2)
    else
      x(1:n, 1) = a(1:n, 1) - a(1:n, 2)
      x(1:n, 2) = a(1:n, 2)
      y(1:n, 1) = b(1:n, 1) - b(1:n, 2)
      y(1:n, 2) = b(1:n, 2)
    end if

! Finished
    return
  end subroutine strip_local


!=========================================================================================
! Own points u, surface points y, tangents j (eq:cv-map) of fam at the local points l
! (vertex order o); lanes 1 to n.

  pure subroutine lane_points(fam, o, n, l, u, y, j)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: fam
    integer, intent(in) :: o(3)
    integer, value :: n
    real(dp), intent(in) :: l(pm_gauss_max_n, 2)
    real(dp), intent(inout) :: u(pm_gauss_max_n, 2), y(pm_gauss_max_n, 3)
    real(dp), intent(inout) :: j(pm_gauss_max_n, 3, 2)

! Local variables
    real(dp) :: b(pm_gauss_max_n, 3)
    integer :: i, c, i2, i3

    i2 = findloc(o, 2, 1)
    i3 = findloc(o, 3, 1)
    b(1:n, 1) = 1 - l(1:n, 1) - l(1:n, 2)
    b(1:n, 2:3) = l(1:n, 1:2)
    u(1:n, 1) = b(1:n, i2)
    u(1:n, 2) = b(1:n, i3)
    do c = 1, 3
      do i = 1, n
        y(i, c) = fam%c(c, 1) + u(i, 1)*(fam%c(c, 2) + u(i, 1)*fam%c(c, 4) + &
             u(i, 2)*fam%c(c, 5)) + u(i, 2)*(fam%c(c, 3) + u(i, 2)*fam%c(c, 6))
        j(i, c, 1) = fam%c(c, 2) + 2*u(i, 1)*fam%c(c, 4) + u(i, 2)*fam%c(c, 5)
        j(i, c, 2) = fam%c(c, 3) + u(i, 1)*fam%c(c, 5) + 2*u(i, 2)*fam%c(c, 6)
      end do
    end do

! Finished
    return
  end subroutine lane_points


!=========================================================================================
! Lagrange shapes sh (lane, m) of degree p at the own points u, as pm_shape_eval.

  pure subroutine lane_shapes(p, n, u, sh)
    implicit none

! Parameters
    integer, value :: p, n
    real(dp), intent(in) :: u(pm_gauss_max_n, 2)
    real(dp), intent(inout) :: sh(pm_gauss_max_n, ms)

! Local variables
    real(dp), parameter :: rfact(0:3) = [1.0_dp, 1.0_dp, 0.5_dp, 1.0_dp/6]
    real(dp) :: r(pm_gauss_max_n, 0:3, 3), b(pm_gauss_max_n, 3)
    integer :: i, c, kk, j

    b(1:n, 1) = 1 - u(1:n, 1) - u(1:n, 2)
    b(1:n, 2:3) = u(1:n, 1:2)
    do c = 1, 3
      r(1:n, 0, c) = 1
      do kk = 1, p
        r(1:n, kk, c) = r(1:n, kk - 1, c)*(p*b(1:n, c) - (kk - 1))
      end do
      do kk = 2, p
        r(1:n, kk, c) = r(1:n, kk, c)*rfact(kk)
      end do
    end do
    do j = 1, (p + 1)*(p + 2)/2
      do i = 1, n
        sh(i, j) = r(i, node_abc(1, j, p), 1)*r(i, node_abc(2, j, p), 2)* &
             r(i, node_abc(3, j, p), 3)
      end do
    end do

! Finished
    return
  end subroutine lane_shapes


!=========================================================================================
! Turned tangents v (lane, 3, i) = n x j_i, n the unit normal.

  pure subroutine lane_turn(n, j, v)
    implicit none

! Parameters
    integer, value :: n
    real(dp), intent(in) :: j(pm_gauss_max_n, 3, 2)
    real(dp), intent(inout) :: v(pm_gauss_max_n, 3, 2)

! Local variables
    real(dp) :: n1, n2, n3, h
    integer :: i, c

    do i = 1, n
      n1 = j(i, 2, 1)*j(i, 3, 2) - j(i, 3, 1)*j(i, 2, 2)
      n2 = j(i, 3, 1)*j(i, 1, 2) - j(i, 1, 1)*j(i, 3, 2)
      n3 = j(i, 1, 1)*j(i, 2, 2) - j(i, 2, 1)*j(i, 1, 2)
      h = 1/sqrt(n1*n1 + n2*n2 + n3*n3)
      n1 = n1*h
      n2 = n2*h
      n3 = n3*h
      do c = 1, 2
        v(i, 1, c) = n2*j(i, 3, c) - n3*j(i, 2, c)
        v(i, 2, c) = n3*j(i, 1, c) - n1*j(i, 3, c)
        v(i, 3, c) = n1*j(i, 2, c) - n2*j(i, 1, c)
      end do
    end do

! Finished
    return
  end subroutine lane_turn


!=========================================================================================
! Test tangents at the own points u, from j in tj: tj for L, K and tv for nL, nK.  Plain:
! tj = j, tv = n x j.  Rotated: tj = n x j, tv = -j, divergence shapes qd (lane, m, 2) of
! the tables fm (as lane_source).  tv only if turn.

  pure subroutine lane_test(fam, n, u, turn, tj, tv, qd)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: fam
    integer, value :: n
    logical, value :: turn
    real(dp), intent(in) :: u(pm_gauss_max_n, 2)
    real(dp), intent(inout) :: tj(pm_gauss_max_n, 3, 2), tv(pm_gauss_max_n, 3, 2)
    real(dp), intent(inout) :: qd(pm_gauss_max_n, ms, 2)

! Local variables
    real(dp) :: ph(pm_gauss_max_n, ms, 3), sb(pm_gauss_max_n, 3, 2)
    integer :: i, m

    if (.not.fam%rot) then
      if (turn) call lane_turn(n, tj, tv)
      return
    end if
    m = (fam%p + 1)*(fam%p + 2)/2
    call lane_source(fam, n, u, tj, ph, sb)
    do i = 1, merge(2, 0, turn)
      tv(1:n, :, i) = -tj(1:n, :, i)
    end do
    tj(1:n, :, :) = sb(1:n, :, :)
    qd(1:n, 1:m, 1:2) = ph(1:n, 1:m, 2:3)

! Finished
    return
  end subroutine lane_test


!=========================================================================================
! c (lane, 3, i) = a_i x d, i = 1, 2.

  pure subroutine lane_cross(n, a, d, c)
    implicit none

! Parameters
    integer, value :: n
    real(dp), intent(in) :: a(pm_gauss_max_n, 3, 2), d(pm_gauss_max_n, 3)
    real(dp), intent(inout) :: c(pm_gauss_max_n, 3, 2)

! Local variables
    integer :: i, l

    do l = 1, 2
      do i = 1, n
        c(i, 1, l) = a(i, 2, l)*d(i, 3) - a(i, 3, l)*d(i, 2)
        c(i, 2, l) = a(i, 3, l)*d(i, 1) - a(i, 1, l)*d(i, 3)
        c(i, 3, l) = a(i, 1, l)*d(i, 2) - a(i, 2, l)*d(i, 1)
      end do
    end do

! Finished
    return
  end subroutine lane_cross


!=========================================================================================
! f (lane, c) = kr a_i . b_j, f (lane, 4 + c) = ki a_i . b_j, c = i + 2 (j - 1).

  pure subroutine lane_factors(n, a, b, kr, ki, f)
    implicit none

! Parameters
    integer, value :: n
    real(dp), intent(in) :: a(pm_gauss_max_n, 3, 2), b(pm_gauss_max_n, 3, 2)
    real(dp), intent(in) :: kr(pm_gauss_max_n), ki(pm_gauss_max_n)
    real(dp), intent(inout) :: f(pm_gauss_max_n, 8)

! Local variables
    real(dp) :: s
    integer :: i, c, ia, ib

    do c = 1, 4
      ia = 1 + mod(c - 1, 2)
      ib = 1 + (c - 1)/2
      do i = 1, n
        s = a(i, 1, ia)*b(i, 1, ib) + a(i, 2, ia)*b(i, 2, ib) + a(i, 3, ia)*b(i, 3, ib)
        f(i, c) = kr(i)*s
        f(i, 4 + c) = ki(i)*s
      end do
    end do

! Finished
    return
  end subroutine lane_factors


!=========================================================================================
! Source side at the own points u, tangents j: J f = sum_j,m ph (m, 1) T_j (m) sb_j, div
! f dS = sum_q,m ph (m, q') D_q (m).  Plain: shapes, T_j = fh_j, sb = j, D_1 = dh, q' = 1;
! rotated (as pm_crot_weights): monomials, T_j = D_j = fm (:, :, j), q' = 1 + q.

  pure subroutine lane_source(fam, n, u, j, ph, sb)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: fam
    integer, value :: n
    real(dp), intent(in) :: u(pm_gauss_max_n, 2), j(pm_gauss_max_n, 3, 2)
    real(dp), intent(inout) :: ph(pm_gauss_max_n, ms, 3), sb(pm_gauss_max_n, 3, 2)

! Local variables
    real(dp) :: pu(-1:3), pv(-1:3), j1(3), j2(3), h(3, 3), g11, g12, g22, det, jd
    real(dp) :: d11(2), d12(2), d22(2), dd(2), c1, c2, q12, q22, q11, mo, m1, m2
    integer :: i, a, b, q

    if (.not.fam%rot) then
      call lane_shapes(fam%p, n, u, ph(:, :, 1))
      sb(1:n, :, :) = j(1:n, :, :)
      return
    end if
    h(:, 1) = 2*fam%c(:, 4)
    h(:, 2) = fam%c(:, 5)
    h(:, 3) = 2*fam%c(:, 6)
    pu(-1) = 0
    pv(-1) = 0
    pu(0) = 1
    pv(0) = 1
    do i = 1, n
      j1 = j(i, :, 1)
      j2 = j(i, :, 2)
      g11 = dot_product(j1, j1)
      g12 = dot_product(j1, j2)
      g22 = dot_product(j2, j2)
      det = g11*g22 - g12*g12
      jd = sqrt(det)
      sb(i, :, 1) = (g11*j2 - g12*j1)/jd
      sb(i, :, 2) = (g12*j2 - g22*j1)/jd
      d11 = 2*[dot_product(j1, h(:, 1)), dot_product(j1, h(:, 2))]
      d12 = [dot_product(h(:, 1), j2) + dot_product(j1, h(:, 2)), &
           dot_product(h(:, 2), j2) + dot_product(j1, h(:, 3))]
      d22 = 2*[dot_product(j2, h(:, 2)), dot_product(j2, h(:, 3))]
      dd = d11*g22 + g11*d22 - 2*g12*d12
      c1 = (d11(2) - d12(1))/jd + (g12*dd(1) - g11*dd(2))/(2*jd*det)
      c2 = (d12(2) - d22(1))/jd + (g22*dd(1) - g12*dd(2))/(2*jd*det)
      q12 = g12/jd
      q22 = g22/jd
      q11 = g11/jd
      do a = 1, fam%p
        pu(a) = pu(a - 1)*u(i, 1)
        pv(a) = pv(a - 1)*u(i, 2)
      end do
      do a = 0, fam%p
        do b = 0, fam%p - a
          q = (a + b)*(a + b + 1)/2 + b + 1
          mo = pu(a)*pv(b)
          m1 = a*pu(a - 1)*pv(b)
          m2 = b*pu(a)*pv(b - 1)
          ph(i, q, 1) = mo
          ph(i, q, 2) = c1*mo - q12*m1 + q11*m2
          ph(i, q, 3) = c2*mo - q22*m1 + q12*m2
        end do
      end do
    end do

! Finished
    return
  end subroutine lane_source


!=========================================================================================
! Self-pair identity terms (rule gram_n x gram_n): i4k (a, b) = int f_a.(n x f_b) dS,
! i4nk (a, b) = int (n x f_a).(n x f_b) dS.

  pure subroutine identity_terms(ft, fs, ops, i4k, i4nk)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: ft, fs
    integer, value :: ops
    real(dp), intent(inout) :: i4k(:, :), i4nk(:, :)

! Local variables
    integer, parameter :: mb = pm_max_bf
    real(dp) :: g(pm_gauss_max_n), gw(pm_gauss_max_n), y(3), j1(3), j2(3), l(2), wq
    real(dp) :: wt(4, mb), wnt(3, mb), ws(4, mb), wns(3, mb)
    integer :: ot(3), os(3), i, j, ia, ib, st

    call pm_gauss_1d(gram_n, g, gw, st)
    call local_orders(ft, fs, ot, os)
    do i = 1, gram_n
      do j = 1, gram_n
        l = [g(i), g(j)*(1 - g(i))]
        call point_weights(ft, own_point(ot, l), y, wt, wnt)
        call point_weights(fs, own_point(os, l), y, ws, wns)
        call pm_cpoint(ft%c, l(1), l(2), y, j1, j2)
        wq = gw(i)*gw(j)*(1 - g(i))/norm2(cross3(j1, j2))
        do ib = 1, fs%nbf
          do ia = 1, ft%nbf
            if (iand(ops, pm_op_k).ne.0) i4k(ia, ib) = i4k(ia, ib) + &
                 wq*dot_product(wt(1:3, ia), wns(:, ib))
            if (iand(ops, pm_op_nk).ne.0) i4nk(ia, ib) = i4nk(ia, ib) + &
                 wq*dot_product(wnt(:, ia), wns(:, ib))
          end do
        end do
      end do
    end do

! Finished
    return
  end subroutine identity_terms


!=========================================================================================
! Points of the far rule padded to a multiple of 4: n > 0 collapsed Gauss n x n, else the
! symmetric rule of degree >= d.

  pure integer function rule_lanes(n, d)
    implicit none

! Parameters
    integer, value :: n, d

! Local variables
    integer :: r, rd

    if (n.gt.0) then
      rule_lanes = n*n
    else
      call pm_tri_index(d, r, rd)
      rule_lanes = tri_start(r + 1) - tri_start(r)
    end if
    rule_lanes = 4*((rule_lanes + 3)/4)

! Finished
    return
  end function rule_lanes


!=========================================================================================
! Far rule (rule_lanes): nq reference points uv, weights wq, degree-p shape values sh
! (not for a rotated family).

  pure subroutine rule_points(p, rot, n, d, nq, uv, wq, sh)
    implicit none

! Parameters
    integer, value :: p, n, d
    logical, value :: rot
    integer, intent(out) :: nq
    real(dp), intent(out) :: uv(:, :), wq(:), sh(:, :)

! Local variables
    real(dp) :: g(pm_gauss_max_n), gw(pm_gauss_max_n), b(3, pm_tri_max_points)
    real(dp) :: bw(pm_tri_max_points)
    integer :: i, j, q, st

    if (n.gt.0) then
      call pm_gauss_1d(n, g, gw, st)
      nq = n*n
      do q = 1, nq
        i = 1 + (q - 1)/n
        j = q - n*(i - 1)
        uv(1, q) = g(i)
        uv(2, q) = g(j)*(1 - g(i))
        wq(q) = gw(i)*gw(j)*(1 - g(i))
      end do
    else
      call pm_tri_rule(d, i, nq, b, bw, st)
      do q = 1, nq
        uv(1, q) = b(2, q)
        uv(2, q) = b(3, q)
        wq(q) = bw(q)/2
      end do
    end if
    if (rot) return
    do q = 1, nq
      call pm_shape_eval(p, [1 - uv(1, q) - uv(2, q), uv(1, q), uv(2, q)], sh(:, q), st)
    end do

! Finished
    return
  end subroutine rule_points


!=========================================================================================
! Far rule (rule_points) on fam: points y; weights w (lane, 1:4, point) = f dS, div f
! dS (rotated: n x f), wn (lane, 1:3, point) = n x f dS; padding zero.

  pure subroutine rule_weights(fam, nl, nq, uv, wq, sh, y, w, wn)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: fam
    integer, value :: nl, nq
    real(dp), intent(in) :: uv(2, nl), wq(nl), sh(ms, nl)
    real(dp), intent(out) :: y(nl, 3), w(pm_max_bf, 4, nl)
    real(dp), intent(out), optional :: wn(pm_max_bf, 3, nl)

! Local variables
    real(dp) :: j1(3), j2(3), nn(3), yq(3)
    ! Tables by function first: fh (1), fh (2), dh; padding zero.
    real(dp) :: tt(pm_max_bf, 3, ms), fu(4), fv(4), dv(4)
    integer :: j, q, a, m, nv, nb

    m = (fam%p + 1)*(fam%p + 2)/2
    nb = fam%nbf
    nv = 4*((nb + 3)/4)
    if (.not.fam%rot) then
      do j = 1, m
        do a = 1, nb
          tt(a, 1, j) = fam%fh(1, j, a)
          tt(a, 2, j) = fam%fh(2, j, a)
          tt(a, 3, j) = fam%dh(j, a)
        end do
        tt(nb + 1:nv, :, j) = 0
      end do
    end if
    do q = 1, nq
      call pm_cpoint(fam%c, uv(1, q), uv(2, q), yq, j1, j2)
      y(q, 1) = yq(1)
      y(q, 2) = yq(2)
      y(q, 3) = yq(3)
      if (fam%rot) then
        call pm_crot_weights(fam%c, fam%p, nv, fam%fm, uv(:, q), w(:, :, q))
        do j = 1, 4
          w(1:nv, j, q) = wq(q)*w(1:nv, j, q)
        end do
      else
        do a = 1, nv, 4
          fu = 0
          fv = 0
          dv = 0
          do j = 1, m
            fu = fu + tt(a:a + 3, 1, j)*sh(j, q)
            fv = fv + tt(a:a + 3, 2, j)*sh(j, q)
            dv = dv + tt(a:a + 3, 3, j)*sh(j, q)
          end do
          w(a:a + 3, 1, q) = wq(q)*(j1(1)*fu + j2(1)*fv)
          w(a:a + 3, 2, q) = wq(q)*(j1(2)*fu + j2(2)*fv)
          w(a:a + 3, 3, q) = wq(q)*(j1(3)*fu + j2(3)*fv)
          w(a:a + 3, 4, q) = wq(q)*dv
        end do
      end if
      if (.not.present(wn)) cycle
      nn(1) = j1(2)*j2(3) - j1(3)*j2(2)
      nn(2) = j1(3)*j2(1) - j1(1)*j2(3)
      nn(3) = j1(1)*j2(2) - j1(2)*j2(1)
      nn = nn/sqrt(nn(1)**2 + nn(2)**2 + nn(3)**2)
      do a = 1, nv
        wn(a, 1, q) = nn(2)*w(a, 3, q) - nn(3)*w(a, 2, q)
        wn(a, 2, q) = nn(3)*w(a, 1, q) - nn(1)*w(a, 3, q)
        wn(a, 3, q) = nn(1)*w(a, 2, q) - nn(2)*w(a, 1, q)
      end do
    end do
    do q = nq + 1, nl
      y(q, :) = y(1, :)
      w(1:nv, :, q) = 0
      if (present(wn)) wn(1:nv, :, q) = 0
    end do

! Finished
    return
  end subroutine rule_weights


!=========================================================================================
! Far-rule potentials at x (eq:cv-potl) of the weights ws at ys: A, Phi if ops has L or
! nL; grad Phi if nL; C if K or nK.

  pure subroutine lane_potentials(k, x, nl, ys, ws, nv, ops, ar, ai, pr, pim, dr, di, &
       cr, ci)
    implicit none

! Parameters
    complex(dp), value :: k
    integer, value :: nl, nv, ops
    real(dp), intent(in) :: x(3), ys(nl, 3), ws(pm_max_bf, 4, nl)
    ! Explicit shapes: unit stride in the lanes at every call site.
    real(dp), intent(out) :: ar(pm_max_bf, 3), ai(pm_max_bf, 3), pr(pm_max_bf)
    real(dp), intent(out) :: pim(pm_max_bf), dr(pm_max_bf, 3), di(pm_max_bf, 3)
    real(dp), intent(out) :: cr(pm_max_bf, 3), ci(pm_max_bf, 3)

! Local variables
    real(dp) :: dd(nl, 3), r(nl), er(nl), ei(nl), gr(nl), gi(nl), hr(nl, 3), hi(nl, 3)
    real(dp) :: ri, a, b
    real(dp) :: r1(4), r2(4), r3(4), r4(4), i1(4), i2(4), i3(4), i4(4)
    integer :: s, i, l0, l1

    do s = 1, nl
      dd(s, 1) = ys(s, 1) - x(1)
      dd(s, 2) = ys(s, 2) - x(2)
      dd(s, 3) = ys(s, 3) - x(3)
      r(s) = sqrt(dd(s, 1)**2 + dd(s, 2)**2 + dd(s, 3)**2)
    end do
    call pm_eik(k, r, nl, er, ei)
    do s = 1, nl
      ri = 1/(pi4*r(s))
      gr(s) = er(s)*ri
      gi(s) = ei(s)*ri
    end do
    if (iand(ops, op_grad).ne.0) then
      ! grad g = -kappa D, D = y - x, kappa = (ik r - 1) g / r^2 (eq:cv-grad).
      do s = 1, nl
        ri = 1/r(s)
        a = (1 + aimag(k)*r(s))*ri*ri
        b = -real(k)*ri
        do i = 1, 3
          hr(s, i) = (a*gr(s) - b*gi(s))*dd(s, i)
          hi(s, i) = (a*gi(s) + b*gr(s))*dd(s, i)
        end do
      end do
    end if
    do l0 = 1, nv, 4
      l1 = l0 + 3
      if (iand(ops, op_pot).ne.0) then
        r1 = 0
        r2 = 0
        r3 = 0
        r4 = 0
        i1 = 0
        i2 = 0
        i3 = 0
        i4 = 0
        do s = 1, nl
          r1 = r1 + gr(s)*ws(l0:l1, 1, s)
          i1 = i1 + gi(s)*ws(l0:l1, 1, s)
          r2 = r2 + gr(s)*ws(l0:l1, 2, s)
          i2 = i2 + gi(s)*ws(l0:l1, 2, s)
          r3 = r3 + gr(s)*ws(l0:l1, 3, s)
          i3 = i3 + gi(s)*ws(l0:l1, 3, s)
          r4 = r4 + gr(s)*ws(l0:l1, 4, s)
          i4 = i4 + gi(s)*ws(l0:l1, 4, s)
        end do
        ar(l0:l1, 1) = r1
        ar(l0:l1, 2) = r2
        ar(l0:l1, 3) = r3
        ai(l0:l1, 1) = i1
        ai(l0:l1, 2) = i2
        ai(l0:l1, 3) = i3
        pr(l0:l1) = r4
        pim(l0:l1) = i4
      end if
      if (iand(ops, pm_op_nl).ne.0) then
        r1 = 0
        r2 = 0
        r3 = 0
        i1 = 0
        i2 = 0
        i3 = 0
        do s = 1, nl
          r1 = r1 + hr(s, 1)*ws(l0:l1, 4, s)
          i1 = i1 + hi(s, 1)*ws(l0:l1, 4, s)
          r2 = r2 + hr(s, 2)*ws(l0:l1, 4, s)
          i2 = i2 + hi(s, 2)*ws(l0:l1, 4, s)
          r3 = r3 + hr(s, 3)*ws(l0:l1, 4, s)
          i3 = i3 + hi(s, 3)*ws(l0:l1, 4, s)
        end do
        dr(l0:l1, 1) = r1
        dr(l0:l1, 2) = r2
        dr(l0:l1, 3) = r3
        di(l0:l1, 1) = i1
        di(l0:l1, 2) = i2
        di(l0:l1, 3) = i3
      end if
      if (iand(ops, op_curl).ne.0) then
        r1 = 0
        r2 = 0
        r3 = 0
        i1 = 0
        i2 = 0
        i3 = 0
        do s = 1, nl
          r1 = r1 + hr(s, 2)*ws(l0:l1, 3, s) - hr(s, 3)*ws(l0:l1, 2, s)
          i1 = i1 + hi(s, 2)*ws(l0:l1, 3, s) - hi(s, 3)*ws(l0:l1, 2, s)
          r2 = r2 + hr(s, 3)*ws(l0:l1, 1, s) - hr(s, 1)*ws(l0:l1, 3, s)
          i2 = i2 + hi(s, 3)*ws(l0:l1, 1, s) - hi(s, 1)*ws(l0:l1, 3, s)
          r3 = r3 + hr(s, 1)*ws(l0:l1, 2, s) - hr(s, 2)*ws(l0:l1, 1, s)
          i3 = i3 + hi(s, 1)*ws(l0:l1, 2, s) - hi(s, 2)*ws(l0:l1, 1, s)
        end do
        cr(l0:l1, 1) = r1
        cr(l0:l1, 2) = r2
        cr(l0:l1, 3) = r3
        ci(l0:l1, 1) = i1
        ci(l0:l1, 2) = i2
        ci(l0:l1, 3) = i3
      end if
    end do

! Finished
    return
  end subroutine lane_potentials


!=========================================================================================
! t (lane, a, 1) += w (a, 1:3).xr (lane, 1:3), t (lane, a, 2) with xi; a = 1 .. nbt.

  pure subroutine lane_dot(nbt, nv, w, xr, xi, t)
    implicit none

! Parameters
    integer, value :: nbt, nv
    real(dp), intent(in) :: w(pm_max_bf, 3), xr(pm_max_bf, 3), xi(pm_max_bf, 3)
    real(dp), intent(inout) :: t(pm_max_bf, pm_max_bf, 2)

! Local variables
    real(dp) :: r1(4), r2(4), r3(4), i1(4), i2(4), i3(4)
    integer :: a, l0

    do l0 = 1, nv, 4
      r1 = xr(l0:l0 + 3, 1)
      r2 = xr(l0:l0 + 3, 2)
      r3 = xr(l0:l0 + 3, 3)
      i1 = xi(l0:l0 + 3, 1)
      i2 = xi(l0:l0 + 3, 2)
      i3 = xi(l0:l0 + 3, 3)
      do a = 1, nbt
        t(l0:l0 + 3, a, 1) = t(l0:l0 + 3, a, 1) + w(a, 1)*r1 + w(a, 2)*r2 + w(a, 3)*r3
        t(l0:l0 + 3, a, 2) = t(l0:l0 + 3, a, 2) + w(a, 1)*i1 + w(a, 2)*i2 + w(a, 3)*i3
      end do
    end do

! Finished
    return
  end subroutine lane_dot


!=========================================================================================
! lane_dot with four components.

  pure subroutine lane_dot4(nbt, nv, w, xr, xi, t)
    implicit none

! Parameters
    integer, value :: nbt, nv
    real(dp), intent(in) :: w(pm_max_bf, 4), xr(pm_max_bf, 4), xi(pm_max_bf, 4)
    real(dp), intent(inout) :: t(pm_max_bf, pm_max_bf, 2)

! Local variables
    real(dp) :: r1(4), r2(4), r3(4), r4(4), i1(4), i2(4), i3(4), i4(4)
    integer :: a, l0

    do l0 = 1, nv, 4
      r1 = xr(l0:l0 + 3, 1)
      r2 = xr(l0:l0 + 3, 2)
      r3 = xr(l0:l0 + 3, 3)
      r4 = xr(l0:l0 + 3, 4)
      i1 = xi(l0:l0 + 3, 1)
      i2 = xi(l0:l0 + 3, 2)
      i3 = xi(l0:l0 + 3, 3)
      i4 = xi(l0:l0 + 3, 4)
      do a = 1, nbt
        t(l0:l0 + 3, a, 1) = t(l0:l0 + 3, a, 1) + w(a, 1)*r1 + w(a, 2)*r2 + &
             w(a, 3)*r3 + w(a, 4)*r4
        t(l0:l0 + 3, a, 2) = t(l0:l0 + 3, a, 2) + w(a, 1)*i1 + w(a, 2)*i2 + &
             w(a, 3)*i3 + w(a, 4)*i4
      end do
    end do

! Finished
    return
  end subroutine lane_dot4


!=========================================================================================
! Far blocks by the far rule (n, d, nl) on both triangles: per test point the source
! potentials, then test sums t (source lane, test function, part).
! The last complex step rounds by the clone that the compiler makes (FMA form): keep the
! routine in the module of pm_ctested_pair.

  pure subroutine far_blocks(ft, fs, k, ops, n, d, nl, zl, znl, zk, znk)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: ft, fs
    complex(dp), value :: k
    integer, value :: ops, n, d, nl
    complex(dp), intent(inout) :: zl(:, :), znl(:, :), zk(:, :), znk(:, :)

! Local variables
    integer, parameter :: mb = pm_max_bf
    ! Over the nl rule lanes; heap (forced order 40: 2.8 MB).
    real(dp), allocatable :: yt(:, :), ys(:, :), wt(:, :, :), wnt(:, :, :), ws(:, :, :)
    real(dp), allocatable :: uv(:, :), wq(:), sh(:, :)
    real(dp) :: ar(mb, 4), ai(mb, 4), pr(mb), pim(mb), dr(mb, 3), di(mb, 3)
    real(dp) :: cr(mb, 3), ci(mb, 3), t(mb, mb, 8), dv(mb)
    complex(dp) :: ik, k2
    integer :: nq, q, ia, ib, nbt, nbs, nv, l0
    logical :: o(4)

    nbt = ft%nbf
    nbs = fs%nbf
    nv = 4*((nbs + 3)/4)
    o = [(iand(ops, 2**ia).ne.0, ia = 0, 3)]
    allocate (yt(nl, 3), ys(nl, 3), wt(mb, 4, nl), wnt(mb, 3, nl), ws(mb, 4, nl))
    allocate (uv(2, nl), wq(nl), sh(ms, nl))
    call rule_points(ft%p, ft%rot .and. fs%rot, n, d, nq, uv, wq, sh)
    if (iand(ops, op_n).ne.0) then
      call rule_weights(ft, nl, nq, uv, wq, sh, yt, wt, wnt)
    else
      call rule_weights(ft, nl, nq, uv, wq, sh, yt, wt)
    end if
    call rule_weights(fs, nl, nq, uv, wq, sh, ys, ws)
    ik = cmplx(0.0_dp, 1.0_dp, dp)*k
    k2 = 0
    if (o(1) .or. o(2)) k2 = 1/k**2
    t(1:nv, 1:nbt, :) = 0
    do q = 1, nq
      call lane_potentials(k, yt(q, :), nl, ys, ws, nv, ops, ar, ai, pr, pim, dr, di, &
           cr, ci)
      if (o(1)) then
        ! phi / k^2 in component 4.
        ar(1:nv, 4) = -(real(k2)*pr(1:nv) - aimag(k2)*pim(1:nv))
        ai(1:nv, 4) = -(real(k2)*pim(1:nv) + aimag(k2)*pr(1:nv))
        call lane_dot4(nbt, nv, wt(:, :, q), ar, ai, t(:, :, 1:2))
      end if
      if (o(2)) then
        ! A + grad phi / k^2.
        do l0 = 1, 3
          dv(1:nv) = dr(1:nv, l0)
          dr(1:nv, l0) = ar(1:nv, l0) + real(k2)*dv(1:nv) - aimag(k2)*di(1:nv, l0)
          di(1:nv, l0) = ai(1:nv, l0) + real(k2)*di(1:nv, l0) + aimag(k2)*dv(1:nv)
        end do
        call lane_dot(nbt, nv, wnt(:, :, q), dr, di, t(:, :, 3:4))
      end if
      if (o(3)) call lane_dot(nbt, nv, wt(:, :, q), cr, ci, t(:, :, 5:6))
      if (o(4)) call lane_dot(nbt, nv, wnt(:, :, q), cr, ci, t(:, :, 7:8))
    end do
    do ib = 1, nbs
      do ia = 1, nbt
        if (o(1)) zl(ia, ib) = -ik*cmplx(t(ib, ia, 1), t(ib, ia, 2), dp)
        if (o(2)) znl(ia, ib) = -ik*cmplx(t(ib, ia, 3), t(ib, ia, 4), dp)
        if (o(3)) zk(ia, ib) = cmplx(t(ib, ia, 5), t(ib, ia, 6), dp)
        if (o(4)) znk(ia, ib) = cmplx(t(ib, ia, 7), t(ib, ia, 8), dp)
      end do
    end do

! Finished
    return
  end subroutine far_blocks


!=========================================================================================
! Potentials at points x off the surface (eq:cv-potl): a = int g f dS, phi = int g div f
! dS, dphi = grad phi, c = curl a.  Near: extraction; far: symmetric rule.  order <= 0:
! pm_cpoint_order; > 0: remainder and far rule order x order.  Invalid argument: near
! point too far for the curvature; order <= 0 and kd > kd_max.

  pure subroutine pm_cpotentials(fs, k, npts, x, order, a, phi, dphi, c, status)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: fs
    complex(dp), value :: k
    integer, value :: npts, order
    real(dp), intent(in) :: x(3, npts)
    complex(dp), intent(out) :: a(:, :, :), phi(:, :), dphi(:, :, :), c(:, :, :)
    integer, intent(out) :: status

! Local variables
    integer, parameter :: mb = pm_max_bf
    type(pm_cnear_src) :: src(3)
    real(dp), allocatable :: ys(:, :), ws(:, :, :), uv(:, :), wq(:), sh(:, :)
    real(dp) :: ar(mb, 3), ai(mb, 3), pr(mb), pim(mb), dr(mb, 3), di(mb, 3)
    real(dp) :: cr(mb, 3), ci(mb, 3)
    real(dp) :: pt(3, np), kd, rr
    integer :: n, d, nrem, nq, nl, dlast, q, ib, nb, nv, ir
    logical :: ok, on, fin, ready(3)

    status = pm_err_invalid_argument
    if (fs%p.lt.1 .or. npts.lt.1 .or. order.lt.-1 .or. order.gt.pm_gauss_max_n) return
    status = pm_err_nonfinite_input
    if (.not.(ieee_is_finite(real(k)) .and. ieee_is_finite(aimag(k)) .and. &
         all(ieee_is_finite(x)))) return
    status = pm_err_invalid_argument
    kd = abs(k)*fs%dm
    if (order.le.0 .and. kd.gt.kd_max) return
    nb = fs%nbf
    nv = 4*((nb + 3)/4)
    call point_samples(fs%c, pt)
    n = max(order, 0)
    nl = rule_lanes(n, pm_tri_max_degree)
    ! Size of the largest rule; a smaller one has nl lanes at the start (sequence
    ! association in the calls below).
    allocate (ys(nl, 3), ws(mb, 4, nl), uv(2, nl), wq(nl), sh(ms, nl))
    ready = .false.
    fin = .true.
    dlast = -1
    do q = 1, npts
      rr = sample_dist(pt, x(:, q))/fs%dm
      ir = merge(1, 0, rr.lt.point_ratio)
      nrem = order
      d = 0
      if (n.eq.0) call pm_cpoint_order(fs, x(:, q), kd, rr, ir, nrem, d)
      if (ir.gt.0) then
        if (.not.ready(ir)) then
          call pm_cnear_setup(fs%c, fs%p, nb, fs%fh, fs%dh, k, nrem, .true., &
               fs%rot, src(ir))
          ready(ir) = .true.
        end if
        call pm_cnear_potentials(src(ir), x(:, q), a(:, 1:nb, q), phi(1:nb, q), &
             dphi(:, 1:nb, q), c(:, 1:nb, q), ok, on)
        status = pm_err_invalid_argument
        if (.not.ok) return
        fin = fin .and. (on .or. finite_block(a(:, 1:nb, q)) .and. &
             finite_block(dphi(:, 1:nb, q)))
        cycle
      end if
      if (d.ne.dlast) then
        nl = rule_lanes(n, d)
        call rule_points(fs%p, fs%rot, n, d, nq, uv, wq, sh)
        call rule_weights(fs, nl, nq, uv, wq, sh, ys, ws)
      end if
      dlast = d
      call lane_potentials(k, x(:, q), nl, ys, ws, nv, op_all, ar, ai, pr, pim, dr, di, &
           cr, ci)
      do ib = 1, nb
        a(:, ib, q) = cmplx(ar(ib, :), ai(ib, :), dp)
        phi(ib, q) = cmplx(pr(ib), pim(ib), dp)
        dphi(:, ib, q) = cmplx(dr(ib, :), di(ib, :), dp)
        c(:, ib, q) = cmplx(cr(ib, :), ci(ib, :), dp)
      end do
      fin = fin .and. finite_block(a(:, 1:nb, q)) .and. finite_block(dphi(:, 1:nb, q))
    end do
    status = pm_status_ok
    if (.not.fin) status = pm_err_nonfinite_input

! Finished
    return
  end subroutine pm_cpotentials


!=========================================================================================
! Samples pt of the map c for sample_dist.

  pure subroutine point_samples(c, pt)
    implicit none

! Parameters
    real(dp), intent(in) :: c(3, 6)
    real(dp), intent(out) :: pt(3, np)

! Local variables
    real(dp) :: j1(3), j2(3)
    integer :: i, j, n

    n = 0
    do i = 0, sp
      do j = 0, sp - i
        n = n + 1
        call pm_cpoint(c, real(i, dp)/sp, real(j, dp)/sp, pt(:, n), j1, j2)
      end do
    end do

! Finished
    return
  end subroutine point_samples


!=========================================================================================
! Least distance of x to the samples pt.

  pure real(dp) function sample_dist(pt, x)
    implicit none

! Parameters
    real(dp), intent(in) :: pt(3, np), x(3)

! Local variables
    real(dp) :: d2
    integer :: i

    d2 = huge(d2)
    do i = 1, np
      d2 = min(d2, (pt(1, i) - x(1))**2 + (pt(2, i) - x(2))**2 + (pt(3, i) - x(3))**2)
    end do
    sample_dist = sqrt(d2)

! Finished
    return
  end function sample_dist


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

! Finished
    return
  end subroutine pm_cpoint_order


!=========================================================================================
! Plane-wave moments pm (3, nbf, nd) = int f exp(ik d.y) dS (rot: n x f).  order <= 0:
! symmetric rule of degree 2 n - 2, n = pm_pw_order(kd) (n x f: at least pw_rot) +
! (p + 1)/2 (collapsed n x n above the largest degree); > 0: collapsed order x order.
! Invalid argument: order <= 0 and kd > kd_max; dirs not unit vectors.

  pure subroutine pm_cpw(fam, k, nd, dirs, order, rot, pm, status)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: fam
    complex(dp), value :: k
    integer, value :: nd, order
    real(dp), intent(in) :: dirs(3, nd)
    logical, value :: rot
    complex(dp), intent(out) :: pm(:, :, :)
    integer, intent(out) :: status

! Local variables
    integer, parameter :: mb = pm_max_bf
    real(dp), allocatable :: y(:, :), w(:, :, :), wn(:, :, :), t(:), er(:), ei(:)
    real(dp), allocatable :: uv(:, :), wq(:), sh(:, :)
    real(dp) :: sr(mb, 3), si(mb, 3)
    real(dp) :: r1(4), r2(4), r3(4), i1(4), i2(4), i3(4)
    integer :: n, d, nl, nq, nv, s, id, ib, l0, l1

    status = pm_err_invalid_argument
    if (fam%p.lt.1 .or. nd.lt.1 .or. order.lt.-1 .or. order.gt.pm_gauss_max_n) return
    status = pm_err_nonfinite_input
    if (.not.(ieee_is_finite(real(k)) .and. ieee_is_finite(aimag(k)) .and. &
         all(ieee_is_finite(dirs)))) return
    status = pm_err_invalid_argument
    if (.not.all(abs(norm2(dirs, dim=1) - 1.0_dp).le.1.0e-9_dp)) return
    if (order.le.0 .and. abs(k)*fam%dm.gt.kd_max) return
    n = order
    d = 0
    if (n.le.0) then
      n = pm_pw_order(abs(k)*fam%dm)
      if (rot .or. fam%rot) n = max(n, pw_rot)
      n = min(n + (fam%p + 1)/2, pm_gauss_max_n)
      d = 2*n - 2
      if (d.le.pm_tri_max_degree) n = 0
    end if
    nl = rule_lanes(n, d)
    nv = 4*((fam%nbf + 3)/4)
    allocate (y(nl, 3), w(mb, 4, nl), wn(mb, 3, nl), t(nl), er(nl), ei(nl))
    allocate (uv(2, nl), wq(nl), sh(ms, nl))
    call rule_points(fam%p, fam%rot, n, d, nq, uv, wq, sh)
    call rule_weights(fam, nl, nq, uv, wq, sh, y, w, wn)
    if (rot) w(1:nv, 1:3, :) = wn(1:nv, :, :)
    do id = 1, nd
      do s = 1, nl
        t(s) = dirs(1, id)*y(s, 1) + dirs(2, id)*y(s, 2) + dirs(3, id)*y(s, 3)
      end do
      call pm_eik(k, t, nl, er, ei)
      do l0 = 1, nv, 4
        l1 = l0 + 3
        r1 = 0
        r2 = 0
        r3 = 0
        i1 = 0
        i2 = 0
        i3 = 0
        do s = 1, nl
          r1 = r1 + er(s)*w(l0:l1, 1, s)
          i1 = i1 + ei(s)*w(l0:l1, 1, s)
          r2 = r2 + er(s)*w(l0:l1, 2, s)
          i2 = i2 + ei(s)*w(l0:l1, 2, s)
          r3 = r3 + er(s)*w(l0:l1, 3, s)
          i3 = i3 + ei(s)*w(l0:l1, 3, s)
        end do
        sr(l0:l1, 1) = r1
        sr(l0:l1, 2) = r2
        sr(l0:l1, 3) = r3
        si(l0:l1, 1) = i1
        si(l0:l1, 2) = i2
        si(l0:l1, 3) = i3
      end do
      do ib = 1, fam%nbf
        pm(:, ib, id) = cmplx(sr(ib, :), si(ib, :), dp)
      end do
    end do
    status = pm_status_ok
    do id = 1, nd
      if (.not.finite_block(pm(:, 1:fam%nbf, id))) status = pm_err_nonfinite_input
    end do

! Finished
    return
  end subroutine pm_cpw


!=========================================================================================
! Near blocks: outer sinh rule of pm_near_tri (order n) on the curved test triangle,
! source potentials by pm_cnear (remainder nrem) below point_ratio source diameters, else
! by the far rule (nf, df) of T'.  Invalid argument: gap <= gap_min dm.

  pure subroutine near_blocks(ft, fs, k, ops, n, nrem, nf, df, zl, znl, zk, znk, status)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: ft, fs
    complex(dp), value :: k
    integer, value :: ops, n, nrem, nf, df
    complex(dp), intent(inout) :: zl(:, :), znl(:, :), zk(:, :), znk(:, :)
    integer, intent(out) :: status

! Local variables
    integer, parameter :: mb = pm_max_bf
    type(pm_cnear_src) :: src
    type(pm_near_level) :: lv, lu
    real(dp) :: sv(pm_sinh_max), wv(pm_sinh_max), su(pm_sinh_max), wu(pm_sinh_max)
    real(dp), parameter :: corner(2, 3) = reshape([0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, &
         0.0_dp, 1.0_dp], [2, 3])
    real(dp) :: pt(3, 3), ps(3, 3), a0(3), eb(3), ec(3), e(3), dv(3), s(2), rs(2), rt(2)
    real(dp) :: qt(3, 6), qs(3, 6, 3), qr(3, 6), pa(3, 6), pb(3, 6)
    real(dp) :: x(3), wt(4, mb), wnt(3, mb), bary(3), u, v, d, el, en, t, wq, ak, dmax
    real(dp) :: gap, de(3, 3), se(3, 3), dl(3), ce(3)
    complex(dp) :: a(3, mb), phi(mb), dphi(3, mb), c(3, mb), ik
    real(dp) :: sr(mb, 10), si(mb, 10), zr(mb, mb, 4), zi(mb, mb, 4), w(4), wn(3)
    complex(dp) :: ik2, t3(3)
    real(dp), allocatable :: yf(:, :), wf(:, :, :), uv(:, :), wr(:), sh(:, :)
    real(dp) :: sf(3, np), ar(mb, 3), ai(mb, 3), pr(mb), pim(mb), dr(mb, 3), di(mb, 3)
    real(dp) :: cr(mb, 3), ci(mb, 3)
    integer :: ia, ib, ic, l, i, j, iv, iu, nvp, nup, iv1, iu1, nbt, nbs, nb, ne, nl, nq
    integer :: nv, lb
    logical :: grad, ok

    status = pm_err_invalid_argument
    nbt = ft%nbf
    nbs = fs%nbf
    ik = cmplx(0.0_dp, 1.0_dp, dp)*k
    grad = iand(ops, op_grad).ne.0
    call pm_cnear_setup(fs%c, fs%p, nbs, fs%fh, fs%dh, k, nrem, grad, fs%rot, src)
    pt = ft%v
    ps = fs%v
    ak = abs(k)
    dmax = 0
    do i = 1, 3
      do j = 1, 3
        dmax = max(dmax, norm2(pt(:, i) - ps(:, j)))
      end do
    end do
    nb = min(max(n, 1), 32)
    ne = min(near_extra, ceiling(0.5_dp*ak*dmax))
    ! Sums zr + i zi (source lane, test function, block) of the lanes sr + i si: a (1:3),
    ! phi / k^2 (4), a + grad phi / k^2 (5:7), curl a (8:10).
    nv = 4*((nbs + 3)/4)
    ik2 = 0
    if (iand(ops, op_pot).ne.0) ik2 = 1/k**2
    sr(1:nv, :) = 0
    si(1:nv, :) = 0
    zr(1:nv, 1:nbt, :) = 0
    zi(1:nv, 1:nbt, :) = 0

    do l = 1, 3
      call pm_cnear_tri_dist(fs%c, pt(:, l), dv(l), rt)
      call pm_cnear_line(fs%c, corner(:, l), corner(:, mod(l, 3) + 1) - corner(:, l), &
           qs(:, :, l))
    end do
    gap = minval(dv)
    ! Apex a0, rays to edge (b, c): the edge of T nearest to the edges of T'; among
    ! edges about equally near the longest one, so that no ray runs along a near edge.
    do i = 1, 3
      ib = mod(i, 3) + 1
      ic = mod(ib, 3) + 1
      ce(i) = norm2(pt(:, ib) - pt(:, ic))
      call pm_cnear_line(ft%c, corner(:, ib), corner(:, ic) - corner(:, ib), qt)
      do l = 1, 3
        call pm_cnear_closest(qt, 1, qs(:, :, l), 1, s, rs, de(l, i))
        se(l, i) = s(1)
      end do
    end do
    gap = min(gap, minval(de))
    dl = minval(de, 1)
    ia = maxloc(ce, 1, dl.le.near_tie*minval(dl))
    ib = mod(ia, 3) + 1
    ic = mod(ib, 3) + 1
    ! Centres, with their limits, as pm_near_tri from closest points on the curved
    ! surfaces.
    a0 = pt(:, ia)
    eb = pt(:, ib) - a0
    ec = pt(:, ic) - a0
    el = norm2(ec - eb)
    lv%nc = 0
    call pm_near_center(lv, 0.0_dp, dv(ib)/el)
    call pm_near_center(lv, 1.0_dp, dv(ic)/el)
    ! Edges (a, b) and (c, a) of T to the edges of T': centre at v = 0 or 1.
    do l = 1, 3
      if (se(l, ic).gt.1.0e-6_dp) &
           call pm_near_center(lv, 0.0_dp, de(l, ic)/(max(se(l, ic), 0.1_dp)*el))
      if (1 - se(l, ib).gt.1.0e-6_dp) &
           call pm_near_center(lv, 1.0_dp, de(l, ib)/(max(1 - se(l, ib), 0.1_dp)*el))
    end do
    pa = 0
    pa(:, 1) = a0
    pb = 0
    do l = 1, 3
      ! Edge l of T' to T.
      call pm_cnear_closest(qs(:, :, l), 1, ft%c, 2, s, rt, d)
      if (inside(rt)) gap = min(gap, d)
      call collapsed(rt, u, v)
      if (u.gt.1.0e-6_dp .and. u.le.1 .and. v.ge.0 .and. v.le.1) &
           call pm_near_center(lv, v, d/(max(u, 0.1_dp)*el))
      ! Apex to edge l: closest point of the edge, then its foot on T.
      call pm_cnear_closest(pa, 0, qs(:, :, l), 1, s, rs, d)
      gap = min(gap, d)
      pb(:, 1) = qs(:, 1, l) + rs(1)*(qs(:, 2, l) + rs(1)*qs(:, 4, l))
      call pm_cnear_closest(pb, 0, ft%c, 2, s, rt, t)
      call collapsed(rt, u, v)
      if (u.gt.1.0e-6_dp) call pm_near_center(lv, v, d/(max(u, 0.1_dp)*el))
      ! Edge (b, c) to edge l.
      call pm_near_center(lv, se(l, ia), de(l, ia)/el)
      ! Vertex l of T': foot on T.
      pb(:, 1) = ps(:, l)
      call pm_cnear_closest(pb, 0, ft%c, 2, s, rt, d)
      if (inside(rt)) gap = min(gap, d)
      call collapsed(rt, u, v)
      if (u.gt.1.0e-6_dp .and. u.lt.1 .and. v.gt.0 .and. v.lt.1) &
           call pm_near_center(lv, v, d/(max(u, 0.1_dp)*el))
    end do
    if (gap.le.gap_min*max(ft%dm, fs%dm)) return
    call point_samples(fs%c, sf)
    nl = rule_lanes(nf, df)
    allocate (yf(nl, 3), wf(mb, 4, nl), uv(2, nl), wr(nl), sh(ms, nl))
    call rule_points(fs%p, fs%rot, nf, df, nq, uv, wr, sh)
    call rule_weights(fs, nl, nq, uv, wr, sh, yf, wf)
    iv1 = 1
    do while (iv1.gt.0)
      call pm_near_line(nb, ne, lv, ak*el, sv, wv, nvp, iv1)
      do iv = 1, nvp
        v = sv(iv)
        e = (1 - v)*eb + v*ec
        en = norm2(e)
        ! Curved ray: T on the reference line from corner ia.
        call pm_cnear_line(ft%c, corner(:, ia), (1 - v)*corner(:, ib) + &
             v*corner(:, ic) - corner(:, ia), qr)
        lu%nc = 0
        call pm_cnear_closest(qr, 1, fs%c, 2, s, rs, d)
        if (inside(rs)) call pm_near_center(lu, s(1), d/en)
        do l = 1, 3
          call pm_cnear_closest(qr, 1, qs(:, :, l), 1, s, rs, d)
          call pm_near_center(lu, s(1), d/en)
        end do
        iu1 = 1
        do while (iu1.gt.0)
          call pm_near_line(nb, ne, lu, ak*en, su, wu, nup, iu1)
          do iu = 1, nup
            u = su(iu)
            bary(ia) = 1 - u
            bary(ib) = u*(1 - v)
            bary(ic) = u*v
            wq = u*wu(iu)*wv(iv)
            call point_weights(ft, bary(2:3), x, wt, wnt)
            if (sample_dist(sf, x).lt.point_ratio*fs%dm) then
              call pm_cnear_potentials(src, x, a, phi, dphi, c, ok)
              if (.not.ok) return
            else
              call lane_potentials(k, x, nl, yf, wf, nv, ops, ar, ai, pr, pim, dr, di, &
                   cr, ci)
              do j = 1, nbs
                if (iand(ops, op_pot).ne.0) a(:, j) = cmplx(ar(j, :), ai(j, :), dp)
                if (iand(ops, op_pot).ne.0) phi(j) = cmplx(pr(j), pim(j), dp)
                if (iand(ops, pm_op_nl).ne.0) dphi(:, j) = cmplx(dr(j, :), di(j, :), dp)
                if (iand(ops, op_curl).ne.0) c(:, j) = cmplx(cr(j, :), ci(j, :), dp)
              end do
            end if
            do j = 1, nbs
              if (iand(ops, pm_op_l).ne.0) then
                sr(j, 1:3) = real(a(:, j))
                si(j, 1:3) = aimag(a(:, j))
                sr(j, 4) = real(phi(j)*ik2)
                si(j, 4) = aimag(phi(j)*ik2)
              end if
              if (iand(ops, pm_op_nl).ne.0) then
                t3 = a(:, j) + dphi(:, j)*ik2
                sr(j, 5:7) = real(t3)
                si(j, 5:7) = aimag(t3)
              end if
              if (iand(ops, op_curl).ne.0) then
                sr(j, 8:10) = real(c(:, j))
                si(j, 8:10) = aimag(c(:, j))
              end if
            end do
            do i = 1, nbt
              w = wq*wt(:, i)
              wn = wq*wnt(:, i)
              do lb = 1, nv, 4
                if (iand(ops, pm_op_l).ne.0) then
                  zr(lb:lb + 3, i, 1) = zr(lb:lb + 3, i, 1) + w(1)*sr(lb:lb + 3, 1) + &
                       w(2)*sr(lb:lb + 3, 2) + w(3)*sr(lb:lb + 3, 3) - &
                       w(4)*sr(lb:lb + 3, 4)
                  zi(lb:lb + 3, i, 1) = zi(lb:lb + 3, i, 1) + w(1)*si(lb:lb + 3, 1) + &
                       w(2)*si(lb:lb + 3, 2) + w(3)*si(lb:lb + 3, 3) - &
                       w(4)*si(lb:lb + 3, 4)
                end if
                if (iand(ops, pm_op_nl).ne.0) then
                  zr(lb:lb + 3, i, 2) = zr(lb:lb + 3, i, 2) + wn(1)*sr(lb:lb + 3, 5) + &
                       wn(2)*sr(lb:lb + 3, 6) + wn(3)*sr(lb:lb + 3, 7)
                  zi(lb:lb + 3, i, 2) = zi(lb:lb + 3, i, 2) + wn(1)*si(lb:lb + 3, 5) + &
                       wn(2)*si(lb:lb + 3, 6) + wn(3)*si(lb:lb + 3, 7)
                end if
                if (iand(ops, pm_op_k).ne.0) then
                  zr(lb:lb + 3, i, 3) = zr(lb:lb + 3, i, 3) + w(1)*sr(lb:lb + 3, 8) + &
                       w(2)*sr(lb:lb + 3, 9) + w(3)*sr(lb:lb + 3, 10)
                  zi(lb:lb + 3, i, 3) = zi(lb:lb + 3, i, 3) + w(1)*si(lb:lb + 3, 8) + &
                       w(2)*si(lb:lb + 3, 9) + w(3)*si(lb:lb + 3, 10)
                end if
                if (iand(ops, pm_op_nk).ne.0) then
                  zr(lb:lb + 3, i, 4) = zr(lb:lb + 3, i, 4) + wn(1)*sr(lb:lb + 3, 8) + &
                       wn(2)*sr(lb:lb + 3, 9) + wn(3)*sr(lb:lb + 3, 10)
                  zi(lb:lb + 3, i, 4) = zi(lb:lb + 3, i, 4) + wn(1)*si(lb:lb + 3, 8) + &
                       wn(2)*si(lb:lb + 3, 9) + wn(3)*si(lb:lb + 3, 10)
                end if
              end do
            end do
          end do
        end do
      end do
    end do
    do j = 1, nbs
      do i = 1, nbt
        if (iand(ops, pm_op_l).ne.0) zl(i, j) = -ik*cmplx(zr(j, i, 1), zi(j, i, 1), dp)
        if (iand(ops, pm_op_nl).ne.0) znl(i, j) = -ik*cmplx(zr(j, i, 2), zi(j, i, 2), dp)
        if (iand(ops, pm_op_k).ne.0) zk(i, j) = cmplx(zr(j, i, 3), zi(j, i, 3), dp)
        if (iand(ops, pm_op_nk).ne.0) znk(i, j) = cmplx(zr(j, i, 4), zi(j, i, 4), dp)
      end do
    end do
    status = pm_status_ok

! Finished
    return

  contains

    ! Collapsed coordinates u, v (apex ia, v towards ic) of the reference point r.
    pure subroutine collapsed(r, u, v)
      real(dp), intent(in) :: r(2)
      real(dp), intent(out) :: u, v
      real(dp) :: b(3)

      b = [1 - r(1) - r(2), r(1), r(2)]
      u = 1 - b(ia)
      v = 0
      if (u.gt.tiny(1.0_dp)) v = b(ic)/u
    end subroutine collapsed

    ! Reference point r inside the triangle.
    pure logical function inside(r)
      real(dp), intent(in) :: r(2)

      inside = r(1).ge.0 .and. r(2).ge.0 .and. r(1) + r(2).le.1
    end function inside
  end subroutine near_blocks

end module pm_curved
