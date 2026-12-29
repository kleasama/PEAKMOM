! Moments A, B, C, D of triangle pairs, point potentials, plane-wave moments; orders
! from pm_orders.  Handbook ch:routes.
!   Classes:      snap_pair, pm_classify
!   Pair routes:  pm_mom_pair, pm_pair_moments, edge_block; touching (pm_touch), near
!                 (pm_near), far (pm_far)
!   One triangle: pm_mom_point, pm_mom_pw, source_check
!   Healthy conforming mesh: pairs meet only at shared vertices or edges.

module pm_moments
! Constants
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use pm_kinds, only: dp, pm_status_ok, pm_err_invalid_argument, &
       pm_err_nonfinite_input, pm_err_degenerate_triangle
! Interfaces
  use pm_shapes, only: pm_max_shapes
  use pm_geom, only: dist2, tri_check, tri_diam, tri_radius, tri_dist, seg_tri_dist
  use pm_touch, only: pm_touch_tri, pm_touch_edge
  use pm_near, only: pm_near_tri, pm_near_edge
  use pm_far, only: pm_far_tri, pm_far_edge
  use pm_point, only: pm_point_eval
  use pm_pw, only: pm_pw_eval, pm_pw_order
  use pm_orders, only: pm_opts, opts_ok, route_order, far_degree, touch_order, &
       route_near, route_rem, route_point, route_nedge, frz_rclose, r_far_edge, &
       far_ratio, far_sphere, pw_less, pm_pair_order_max, pm_point_order_max
  use pm_quadrature, only: pm_gauss_max_n

  implicit none

! Private by default.
  private

! Public entities.
  public :: pm_mom_a
  public :: pm_mom_b
  public :: pm_mom_c
  public :: pm_mom_d
  public :: pm_snap
  public :: snap_pair
  public :: pm_pair
  public :: pm_kind_far
  public :: pm_kind_near
  public :: pm_kind_touch
  public :: pm_mom_pair
  public :: pm_classify
  public :: pm_pair_moments
  public :: pm_mom_point
  public :: pm_mom_pw
  public :: finite_block, unit_tol

! Constant definitions
! parts bits: A_ij = int_T N_i int_T' g N_j, C_ij = int_T N_i int_T' dg/dn' N_j,
! B^(l)_ij = int_e_l N_i int_T' g N_j, D^(l)_ij = int_e'_l N_j int_T g N_i; e_l, e'_l edge
! l of T, T' from vertex l + 1 to l + 2 (arc length).
  integer, parameter :: pm_mom_a = 1
  integer, parameter :: pm_mom_b = 2
  integer, parameter :: pm_mom_c = 4
  integer, parameter :: pm_mom_d = 8

! Vertices within pm_snap diameters are one.
  real(dp), parameter :: pm_snap = 1.0e-10_dp
! Unit directions: | |d| - 1 | <= unit_tol.
  real(dp), parameter :: unit_tol = 1.0e-9_dp
! Max |k| diam: phase reductions use default integers (as pm_eik).
  real(dp), parameter :: max_kdiam = 1.0e8_dp

! Type definitions
! Classified pair in frame of T' (pm_classify): snapped local triangles, larger diameter
! dm, shared vertices nsh, distance ratio r, far-rule degree, kind.
  integer, parameter :: pm_kind_far = 1
  integer, parameter :: pm_kind_near = 2
  integer, parameter :: pm_kind_touch = 3
  type pm_pair
    real(dp) :: pt(3, 3), ps(3, 3), dm, r
    integer :: nsh, deg, kind
  end type pm_pair

contains

!=========================================================================================
! Snap each pt vertex within eps onto an unmatched ps vertex, exact matches first (else
! two pt vertices could end on one point); nshared = distinct shared vertices.  Shared
! vertices are bitwise equal after it: the later tests compare with 0.

  pure subroutine snap_pair(pt, ps, eps, nshared)
    implicit none

! Parameters
    real(dp), intent(inout) :: pt(3, 3)
    real(dp), intent(in) :: ps(3, 3)
    real(dp), value :: eps
    integer, intent(out) :: nshared

! Local variables
    real(dp) :: d2, lim
    integer :: pass, i, j
    logical :: matched(3), done(3)

    nshared = 0
    matched = .false.
    done = .false.
    do pass = 1, 2
      lim = merge(0.0_dp, eps*eps, pass.eq.1)
      do i = 1, 3
        if (done(i)) cycle
        do j = 1, 3
          d2 = dist2(pt(:, i), ps(:, j))
          if (.not.matched(j) .and. d2.le.lim) then
            pt(:, i) = ps(:, j)
            matched(j) = .true.
            done(i) = .true.
            nshared = nshared + 1
            exit
          end if
        end do
      end do
    end do

! Finished
    return
  end subroutine snap_pair


!=========================================================================================
! Classify T = pt0, T' = ps0 (alg:classify, tab:classes).  Both checked; dm larger
! diameter, tsum, ssum vertex sums, trad, srad radii about centroids; pc holds both
! translated by -ps0(:, 1).
!   r = bounding-sphere gap/dm.  If r < far_sphere: snap vertices, count shared nsh,
!   and if nsh = 0 set r = exact distance/dm.
!   Kind: touching if nsh > 0, else far if r >= far_ratio, else near.
! Status: invalid if kabs dm > max_kdiam; degenerate if snapping merges two vertices.

  pure subroutine pm_classify(pt0, ps0, dm, kabs, opts, tsum, ssum, trad, srad, pc, &
       status, p, lossy)
    implicit none

! Parameters
    real(dp), intent(in) :: pt0(3, 3), ps0(3, 3), tsum(3), ssum(3)
    real(dp), value :: dm, kabs, trad, srad
    integer, value :: p
    logical, value :: lossy
    type(pm_opts), intent(in) :: opts
    type(pm_pair), intent(out) :: pc
    integer, intent(out) :: status

! Local variables
    real(dp) :: o(3)
    integer :: i

    pc%dm = dm
    pc%deg = 0
    pc%nsh = 0
    pc%kind = pm_kind_near
    status = pm_err_invalid_argument
    if (kabs*dm.gt.max_kdiam) return
    status = pm_status_ok
    o = ps0(:, 1)
    do i = 1, 3
      pc%pt(:, i) = pt0(:, i) - o
      pc%ps(:, i) = ps0(:, i) - o
    end do
    pc%r = (sqrt(dist2(tsum, ssum))/3 - trad - srad)/dm
    if (pc%r.lt.far_sphere) then
      call snap_pair(pc%pt, pc%ps, pm_snap*dm, pc%nsh)
      ! Vertices not distinct at snap distance: collapsed.
      if (min(dist2(pc%pt(:, 1), pc%pt(:, 2)), dist2(pc%pt(:, 2), pc%pt(:, 3)), &
           dist2(pc%pt(:, 3), pc%pt(:, 1))).le.0.0_dp) status = pm_err_degenerate_triangle
      if (status.ne.pm_status_ok) return
      if (pc%nsh.eq.0) pc%r = tri_dist(pc%pt, pc%ps)/dm
    end if
    if (pc%nsh.eq.0) then
      pc%deg = far_degree(opts, kabs*dm, pc%r, p, lossy)
      if (pc%r.ge.far_ratio) pc%kind = pm_kind_far
    else
      pc%kind = pm_kind_touch
    end if

! Finished
    return
  end subroutine pm_classify


!=========================================================================================
! Parts of T = pt0, T' = ps0, order p (pm_pair_moments of classified pair).

  pure subroutine pm_mom_pair(pt0, ps0, p, k, parts, opts, a, b, c, d, status, &
       g, with_g)
    implicit none

! Parameters
    real(dp), intent(in) :: pt0(3, 3), ps0(3, 3)
    integer, value :: p, parts
    complex(dp), value :: k
    type(pm_opts), intent(in) :: opts
    complex(dp), intent(inout) :: a(:, :), b(:, :, :), c(:, :), d(:, :, :)
    integer, intent(out) :: status
    complex(dp), intent(inout), optional :: g(:, :, :)
    logical, intent(out), optional :: with_g

! Local variables
    type(pm_pair) :: pc
    real(dp) :: dm, d2, cond, ct0(3), cs0(3)
    integer :: l

    if (present(with_g)) with_g = .false.
    status = pm_err_invalid_argument
    if (p.lt.1 .or. p.gt.3 .or. .not.opts_ok(opts, pm_pair_order_max)) return
    status = pm_err_nonfinite_input
    if (.not.(ieee_is_finite(real(k)) .and. ieee_is_finite(aimag(k)))) return
    call tri_check(pt0, dm, cond, status)
    if (status.eq.pm_status_ok) call tri_check(ps0, d2, cond, status)
    if (status.ne.pm_status_ok) return
    do l = 1, 3
      ct0(l) = pt0(l, 1) + pt0(l, 2) + pt0(l, 3)
      cs0(l) = ps0(l, 1) + ps0(l, 2) + ps0(l, 3)
    end do
    call pm_classify(pt0, ps0, max(dm, d2), abs(k), opts, ct0, cs0, tri_radius(pt0), &
         tri_radius(ps0), pc, status, p, abs(aimag(k)).gt.0)
    if (status.ne.pm_status_ok) return
    call pm_pair_moments(pc, p, k, parts, opts, a, b, c, d, status, g, with_g)

! Finished
    return
  end subroutine pm_mom_pair


!=========================================================================================
! Parts of pc, order p.  With g: far pair wanting B, C, D returns G_ij = int_T N_i
! int_T' grad g N_j instead, with_g = .true.

  pure subroutine pm_pair_moments(pc, p, k, parts, opts, a, b, c, d, status, &
       g, with_g)
    implicit none

! Parameters
    type(pm_pair), intent(in) :: pc
    integer, value :: p, parts
    complex(dp), value :: k
    type(pm_opts), intent(in) :: opts
    complex(dp), intent(inout) :: a(:, :), b(:, :, :), c(:, :), d(:, :, :)
    integer, intent(out) :: status
    complex(dp), intent(inout), optional :: g(:, :, :)
    logical, intent(out), optional :: with_g

! Local variables
    complex(dp), dimension(pm_max_shapes, pm_max_shapes) :: a1, c1
    complex(dp) :: g1(3, pm_max_shapes, pm_max_shapes), w(pm_max_shapes, pm_max_shapes)
    real(dp) :: kd
    integer :: l, m
    logical :: wa, wc, wg, ok

    if (present(with_g)) with_g = .false.
    status = pm_err_invalid_argument
    if (parts.lt.1 .or. parts.gt.15) return
    m = (p + 1)*(p + 2)/2
    status = pm_status_ok
    wa = iand(parts, pm_mom_a).ne.0
    wc = iand(parts, pm_mom_c).ne.0
    wg = present(g) .and. pc%kind.eq.pm_kind_far .and. &
         iand(parts, pm_mom_b + pm_mom_c + pm_mom_d).ne.0
    if (present(with_g)) with_g = wg
    kd = abs(k)*pc%dm
    if (pc%kind.eq.pm_kind_far .and. (wg .or. wa .or. wc)) then
      call pm_far_tri(pc%pt, pc%ps, p, k, pc%deg, wa, wc .and. .not.wg, wg, a1, c1, g1)
      if (wa) a(1:m, 1:m) = a1(1:m, 1:m)
      if (wc .and. .not.wg) c(1:m, 1:m) = c1(1:m, 1:m)
      if (wg) g(:, 1:m, 1:m) = g1(:, 1:m, 1:m)
    else if ((wa .or. wc) .and. pc%nsh.eq.0) then
      ! Near (pm_kind_near): not far, no shared vertex.  Closer than frz_rclose the outer
      ! rule takes the near edge order.
      call pm_near_tri(pc%pt, pc%ps, p, k, &
           route_order(opts, merge(route_near, route_nedge, pc%r.ge.frz_rclose), kd, p), &
           route_order(opts, route_rem, kd, p), wc, a, c)
    else if (wa .or. wc) then
      call pm_touch_tri(pc%pt, pc%ps, p, k, touch_order(opts, pc%pt, pc%ps, p, kd), wc, &
           a, c)
    end if
    do l = 1, 3
      if (iand(parts, pm_mom_b).ne.0 .and. .not.wg) then
        call edge_block(pc%pt, l, pc%ps, p, k, opts, b(:, :, l))
      end if
      if (iand(parts, pm_mom_d).ne.0 .and. .not.wg) then
        call edge_block(pc%ps, l, pc%pt, p, k, opts, w)
        d(1:m, 1:m, l) = transpose(w(1:m, 1:m))
      end if
    end do

    ! Overflow (lossy k far from pair) is an error.
    ok = .true.
    if (wa) ok = finite_block(a(1:m, 1:m))
    if (wc .and. .not.wg) ok = ok .and. finite_block(c(1:m, 1:m))
    do l = 1, 3
      if (wg) then
        ok = ok .and. finite_block(g(l, 1:m, 1:m))
      else
        if (iand(parts, pm_mom_b).ne.0) ok = ok .and. finite_block(b(1:m, 1:m, l))
        if (iand(parts, pm_mom_d).ne.0) ok = ok .and. finite_block(d(1:m, 1:m, l))
      end if
    end do
    if (.not.ok) status = pm_err_nonfinite_input

! Finished
    return
  end subroutine pm_pair_moments


!=========================================================================================
! B_ij = int_{edge l of T} N_i int_T' g N_j (T = pt, T' = ps): touching if an end is a
! T' vertex; near if distance/diameter < far_ratio; else far.

  pure subroutine edge_block(pt, l, ps, p, k, opts, b)
    implicit none

! Parameters
    real(dp), intent(in) :: pt(3, 3), ps(3, 3)
    integer, value :: l, p
    complex(dp), value :: k
    type(pm_opts), intent(in) :: opts
    complex(dp), intent(out) :: b(:, :)

! Local variables
    real(dp) :: ea(3), eb(3), dm, kd, r
    integer :: j
    logical :: touch

    ea = pt(:, mod(l, 3) + 1)
    eb = pt(:, mod(l + 1, 3) + 1)
    touch = .false.
    do j = 1, 3
      touch = touch .or. sum(abs(ea - ps(:, j))).le.0.0_dp .or. &
           sum(abs(eb - ps(:, j))).le.0.0_dp
    end do
    dm = max(tri_diam(pt), tri_diam(ps))
    kd = abs(k)*dm
    if (touch) then
      call pm_touch_edge(pt, l, ps, p, k, touch_order(opts, pt, ps, p, kd), b)
      return
    end if
    r = seg_tri_dist(ea, eb, ps)/dm
    if (r.lt.far_ratio) then
      call pm_near_edge(pt, l, ps, p, k, route_order(opts, route_nedge, kd, p), &
           route_order(opts, route_rem, kd, p), b)
    else
      call pm_far_edge(pt, l, ps, p, k, far_degree(opts, kd, r_far_edge, p, .false.), b)
    end if

! Finished
    return
  end subroutine edge_block


!=========================================================================================
! S_j = int_T' g N_j, S'_j = int_T' dg/dn' N_j, grad S_j (T' = ps0) at pts(:, i).

  pure subroutine pm_mom_point(ps0, p, k, pts, opts, s, sp, gs, status)
    implicit none

! Parameters
    real(dp), intent(in) :: ps0(3, 3), pts(:, :)
    integer, value :: p
    complex(dp), value :: k
    type(pm_opts), intent(in) :: opts
    complex(dp), intent(out) :: s(:, :), sp(:, :), gs(:, :, :)
    integer, intent(out) :: status

! Local variables
    real(dp) :: o(3), ps(3, 3), dm
    integer :: ip, i, m, n, np

    call source_check(ps0, p, k, opts, dm, status)
    if (status.ne.pm_status_ok) return
    status = pm_err_nonfinite_input
    if (.not.all(ieee_is_finite(pts))) return
    m = (p + 1)*(p + 2)/2
    np = size(pts, 2)
    n = route_order(opts, route_point, 0.0_dp, 1)       ! kd, p not used
    o = ps0(:, 1)
    do i = 1, 3
      ps(:, i) = ps0(:, i) - o
    end do
    do ip = 1, np
      call pm_point_eval(pts(:, ip) - o, ps, p, k, n, max(maxval(abs(ps0)), &
           maxval(abs(pts(:, ip)))), s(:, ip), sp(:, ip), gs(:, :, ip))
    end do
    status = pm_status_ok
    if (.not.(finite_block(s(1:m, 1:np)) .and. finite_block(sp(1:m, 1:np)) .and. &
         finite_block(gs(1, 1:m, 1:np)) .and. finite_block(gs(2, 1:m, 1:np)) .and. &
         finite_block(gs(3, 1:m, 1:np)))) status = pm_err_nonfinite_input

! Finished
    return
  end subroutine pm_mom_point


!=========================================================================================
! P_j(d) = int_T' N_j exp(ik d.y) (T' = ps), unit d = dirs(:, i), collapsed rule of
! order pm_pw_order - pw_less (or opts%order).  Invalid argument: pm_pw_order above the
! largest rule.

  pure subroutine pm_mom_pw(ps, p, k, dirs, opts, pmom, status)
    implicit none

! Parameters
    real(dp), intent(in) :: ps(3, 3), dirs(:, :)
    integer, value :: p
    complex(dp), value :: k
    type(pm_opts), intent(in) :: opts
    complex(dp), intent(out) :: pmom(:, :)
    integer, intent(out) :: status

! Local variables
    real(dp) :: dm
    integer :: m, n

    call source_check(ps, p, k, opts, dm, status)
    if (status.ne.pm_status_ok) return
    status = pm_err_nonfinite_input
    if (.not.all(ieee_is_finite(dirs))) return
    status = pm_err_invalid_argument
    if (.not.all(abs(norm2(dirs, dim=1) - 1.0_dp).le.unit_tol)) return
    n = merge(opts%order, pm_pw_order(abs(k)*dm), opts%order.gt.0)
    if (n.gt.pm_gauss_max_n) return
    if (opts%order.le.0) n = n - pw_less
    m = (p + 1)*(p + 2)/2
    call pm_pw_eval(ps, p, k, dirs, n, pmom)
    status = pm_status_ok
    if (.not.finite_block(pmom(1:m, 1:size(dirs, 2)))) status = pm_err_nonfinite_input

! Finished
    return
  end subroutine pm_mom_pw


!=========================================================================================
! Input status of one triangle ps: 1 <= p <= 3, valid options, finite k, |k| dm <=
! max_kdiam; dm its diameter.

  pure subroutine source_check(ps, p, k, opts, dm, status)
    implicit none

! Parameters
    real(dp), intent(in) :: ps(3, 3)
    integer, value :: p
    complex(dp), value :: k
    type(pm_opts), intent(in) :: opts
    real(dp), intent(out) :: dm
    integer, intent(out) :: status

! Local variables
    real(dp) :: cond

    dm = 0
    status = pm_err_invalid_argument
    if (p.lt.1 .or. p.gt.3 .or. .not.opts_ok(opts, pm_point_order_max)) return
    status = pm_err_nonfinite_input
    if (.not.(ieee_is_finite(real(k)) .and. ieee_is_finite(aimag(k)))) return
    call tri_check(ps, dm, cond, status)
    if (status.ne.pm_status_ok) return
    if (abs(k)*dm.gt.max_kdiam) status = pm_err_invalid_argument

! Finished
    return
  end subroutine source_check


!=========================================================================================
! True if all z finite.

  pure logical function finite_block(z)
    implicit none

! Parameters
    complex(dp), intent(in) :: z(:, :)

    ! 0 x is 0 for finite x, NaN else: one sum, whole SIMD vectors.
    finite_block = abs(sum(0.0_dp*real(z) + 0.0_dp*aimag(z))).le.0.0_dp

! Finished
    return
  end function finite_block

end module pm_moments
