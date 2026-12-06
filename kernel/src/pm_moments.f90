! Moments A, B, C, D of triangle pairs, point potentials, plane-wave moments, with error
! control.  Touching: regularised quadrature; near: collapsed sinh rules over exact
! potentials; far: symmetric triangle rules.  Contact without shared vertex: split into
! touching pieces.

module pm_moments
! Constants
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use pm_kinds, only: dp, pm_status_ok, pm_err_invalid_argument, pm_err_nonfinite_input, &
       pm_err_degenerate_triangle, pm_err_tolerance_not_met, pm_err_overlapping
! Interfaces
  use pm_shapes, only: pm_max_shapes, pm_shape_nodes, pm_shape_eval
  use pm_geom, only: cross3, dist2, tri_check, tri_diam, tri_radius, tri_normal, &
       tri_heights, tri_dist, seg_tri_dist
  use pm_contact, only: pm_max_contacts, pm_max_pieces, pm_contact_points, pm_overlap, &
       pm_split, pm_overlap_pieces
  use pm_quadrature, only: pm_tri_dunavant
  use pm_touch, only: pm_touch_tri, pm_touch_edge
  use pm_near, only: pm_near_tri, pm_near_edge, pm_near_floor, pm_near_thin
  use pm_far, only: pm_far_tri, pm_far_edge, pm_far_model, pm_far_b, pm_far_rule_degree, &
       pm_far_degrees, pm_far_maxdeg
  use pm_point, only: pm_point_eval
  use pm_pw, only: pm_pw_eval, pm_pw_order

  implicit none

! Private by default.
  private

! Public entities.
  public :: pm_mom_a
  public :: pm_mom_b
  public :: pm_mom_c
  public :: pm_mom_d
  public :: cond_eps
  public :: pm_opts
  public :: pm_pair
  public :: pm_edge_ladder
  public :: pm_kind_far
  public :: pm_kind_near
  public :: pm_kind_touch
  public :: pm_kind_overlap
  public :: pm_kind_contact
  public :: pm_kind_lifted
  public :: pm_mom_pair
  public :: pm_classify
  public :: pm_pair_moments
  public :: pm_edge_more
  public :: pm_mom_far
  public :: pm_mom_point
  public :: pm_mom_pw
  public :: opts_ok

! Constant definitions
! parts bits: A_ij = int_T N_i int_T' g N_j, C_ij = int_T N_i int_T' dg/dn' N_j,
! B^(l)_ij = int_e_l N_i int_T' g N_j, D^(l)_ij = int_e'_l N_j int_T g N_i; e_l, e'_l edge
! l of T, T' from vertex l + 1 to l + 2 (arc length).
  integer, parameter :: pm_mom_a = 1
  integer, parameter :: pm_mom_b = 2
  integer, parameter :: pm_mom_c = 4
  integer, parameter :: pm_mom_d = 8

! Point-potential Gauss order sequence.
  integer, parameter :: gauss_orders(9) = [4, 6, 8, 10, 12, 16, 20, 24, 32]
! Touching, near: base order n1 = 4 + (log10(1/tol) - touch_c)/touch_slope (model
! log10 err = -touch_c - touch_slope (n - 4)); confirmed at n1 + 1, escalated to n1 + 3,
! n1 + 7, n1 + 15 (max touch_max) while change > tol.
  real(dp), parameter :: touch_c = 4.6_dp
  real(dp), parameter :: touch_slope = 1.15_dp
  integer, parameter :: touch_max = 32
! Far: change between rules gap degrees apart, credited by e^(-far_credit rate (gap - 1)),
! estimates finer rule, at least far_floor.  Ratio < far_guard: credit_rate, starts with
! a guard rung (rule below first) so never one change only; conditioning >= thin_cond: no
! credit on rung to plateau_rule (needle rules 14 to 20 plateau).  Ratio >= far_guard,
! below thin_cond, adaptive: start at rule whose lower rule start_err predicts within
! tol (far_start); credit previous change over its own span.
  real(dp), parameter :: far_credit = 0.75_dp
  real(dp), parameter :: far_floor = 3.0e-14_dp
  real(dp), parameter :: far_guard = 1.0_dp
  real(dp), parameter :: thin_cond = 10.0_dp
  integer, parameter :: plateau_rule = 20
  real(dp), parameter :: start_err = 0.1_dp
! Ratio from which bounding-sphere gap replaces exact distance.
  real(dp), parameter :: far_sphere = 4.0_dp
! Rounding floor: eps times conditioning d^2/2A of thinner triangle (relative error of
! area, normal from vertices; cap of height 1e-6 d self pair: 2e-11).
  real(dp), parameter :: cond_eps = 4.4e-16_dp
! Piece splits stop two deep (deepest with status 0); deeper split (triangles within snap
! of the other plane) left out by parent.
  integer, parameter :: piece_depth = 2
! Contact, no shared vertex, second triangle within lift_eta/lift_q of diameter of first
! plane and overlapping in projection: lifted.  Near route uses heights scaled to
! lift_eta diam and lift_q times less (pm_kind_lifted, lifted_pair).
  real(dp), parameter :: lift_eta = 5.0e-6_dp
  real(dp), parameter :: lift_q = 4.0_dp
! Calibrated routes and angles: no shared vertex from sphere-gap ratio rs_min; touching
! from angle angle_min (degrees).  Planes with normals parallel within line_guard
! (squared sine) meet in no line.
  real(dp), parameter :: rs_min = 0.25_dp
  real(dp), parameter :: angle_min = 5.0_dp
  real(dp), parameter :: line_guard = 1.0e-24_dp

! Max |k| diam: phase reductions use default integers.
  real(dp), parameter :: max_kdiam = 1.0e8_dp

! Type definitions
! Relative tolerance, far distance/diameter ratio, vertex snap ratio, fixed order (0:
! adaptive with estimates), piece-split depth above pair.
  type pm_opts
    real(dp) :: tol = 1.0e-8_dp
    real(dp) :: far_ratio = 0.25_dp
    real(dp) :: snap = 1.0e-10_dp
    integer :: fixed_order = 0
    integer :: depth = 0
  end type pm_opts

! Classified pair in frame of T' (pm_classify): snapped local triangles, larger diameter
! dm, conditioning cond, shared vertices nsh, distance ratio r, far-rule degree (adaptive
! start) and rate, kind; contact beyond shared vertices: nc points cp; lifted: heights h
! of ps over pt plane before translation rounding; fixed order used (fixed_order -1
! outside calibrated routes and angles runs as 0).
  integer, parameter :: pm_kind_far = 1
  integer, parameter :: pm_kind_near = 2
  integer, parameter :: pm_kind_touch = 3
  integer, parameter :: pm_kind_overlap = 4
  integer, parameter :: pm_kind_contact = 5
  integer, parameter :: pm_kind_lifted = 6
  type pm_pair
    real(dp) :: pt(3, 3), ps(3, 3), dm, cond, r, rate, cp(3, pm_max_contacts), h(3)
    integer :: nsh, deg, kind, nc, fixed_order
  end type pm_pair

! Ladder state of edge block B^(l) (edge l of pt against ps; caller transposes into D):
! last-rung block b, reference b0 (b - b0 = error estimate: previous rung, credited lower
! rule for far edge, b if no ladder), raw change chg, estimate est, near-edge remainder
! er, credit rate, rules d0, d1, guard rung, far thin flag, rung count i.
  type pm_edge_ladder
    complex(dp) :: b(pm_max_shapes, pm_max_shapes), b0(pm_max_shapes, pm_max_shapes)
    real(dp) :: chg, est, er, rate
    integer :: l, i, deg, d0, d1
    logical :: touch, near, guard, thin
  end type pm_edge_ladder

contains

!=========================================================================================
! True if 0 < tol < 1, far_ratio finite > 0, 0 < snap < 1, -1 <= fixed_order <= 64.
! -1: a-priori orders trusted, one evaluation, est = target tolerance (at least floors);
! uncalibrated routes, angles excepted (pm_classify).  Positive: own order, no estimate.

  pure logical function opts_ok(o)
    implicit none

! Parameters
    type(pm_opts), intent(in) :: o

    opts_ok = o%tol.gt.0.0_dp .and. o%tol.lt.1.0_dp .and. o%far_ratio.gt.0.0_dp .and. &
         ieee_is_finite(o%far_ratio) .and. o%snap.gt.0.0_dp .and. o%snap.lt.1.0_dp .and. &
         o%fixed_order.ge.-1 .and. o%fixed_order.le.64

! Finished
    return
  end function opts_ok


!=========================================================================================
! Snap each pt vertex within eps onto an unmatched ps vertex, exact matches first (else
! two pt vertices could end on one point); nshared = distinct shared vertices.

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
! Classified pair pc of checked triangles (larger diameter dm, conditioning cond, vertex
! sums tsum, ssum, radii trad, srad), translated by -ps0(:, 1).  nsh shared vertices
! (only if sphere gap < far_sphere; snap_pair).  r = distance/dm: sphere gap from
! far_sphere, else exact distance if no shared vertex.  Far-rule degree, rate from model
! (b from pm_far_b); far if r >= far_ratio and degree <= pm_far_maxdeg or fixed (fixed
! above it: top rule, pm_far_rule_degree); adaptive far from far_guard below thin_cond:
! degree lowered to start (far_start).  Shared vertices or closer than snap: contact
! (overlap or contact points beyond shared vertices) or touching; top-level contact
! lifted per lift_eta; else near.  fixed_order -1 outside calibrated routes and angles
! (or contact beyond shared vertices): run as 0.  kabs dm > max_kdiam: rejected.

  pure subroutine pm_classify(pt0, ps0, dm, cond, p, kabs, b, opts, tsum, ssum, trad, &
       srad, pc, status)
    implicit none

! Parameters
    real(dp), intent(in) :: pt0(3, 3), ps0(3, 3), tsum(3), ssum(3)
    real(dp), value :: dm, cond, kabs, b, trad, srad
    integer, value :: p
    type(pm_opts), intent(in) :: opts
    type(pm_pair), intent(out) :: pc
    integer, intent(out) :: status

! Local variables
    real(dp) :: o(3), kd, n(3), q(3, 3), rs
    integer :: i

    pc%dm = dm
    pc%cond = cond
    pc%deg = 0
    pc%rate = 0
    pc%r = 0
    pc%nsh = 0
    pc%nc = 0
    pc%h = 0
    pc%kind = pm_kind_near
    pc%fixed_order = opts%fixed_order
    kd = kabs*dm
    status = pm_err_invalid_argument
    if (kd.gt.max_kdiam) return
    status = pm_status_ok
    o = ps0(:, 1)
    do i = 1, 3
      pc%pt(:, i) = pt0(:, i) - o
      pc%ps(:, i) = ps0(:, i) - o
    end do
    pc%r = (sqrt(dist2(tsum, ssum))/3 - trad - srad)/dm
    rs = pc%r
    if (pc%r.lt.far_sphere) then
      call snap_pair(pc%pt, pc%ps, opts%snap*dm, pc%nsh)
      ! Vertices not distinct at snap distance: collapsed.
      if (min(dist2(pc%pt(:, 1), pc%pt(:, 2)), dist2(pc%pt(:, 2), pc%pt(:, 3)), &
           dist2(pc%pt(:, 3), pc%pt(:, 1))).le.0.0_dp) status = pm_err_degenerate_triangle
      if (status.ne.pm_status_ok) return
      if (pc%nsh.eq.0) pc%r = tri_dist(pc%pt, pc%ps)/dm
    end if
    if (opts%fixed_order.lt.0) then
      if (outside(pc, rs)) pc%fixed_order = 0
    end if
    if (pc%nsh.eq.0) then
      call pm_far_model(pc%r, kd, b, p, pc%deg, pc%rate)
      pc%deg = fixed_or(opts, pc%deg)
      if (pc%r.ge.opts%far_ratio .and. (pc%deg.le.pm_far_maxdeg .or. &
           opts%fixed_order.gt.0)) pc%kind = pm_kind_far
      if (pc%kind.eq.pm_kind_far .and. pc%fixed_order.eq.0 .and. pc%r.ge.far_guard &
           .and. cond.lt.thin_cond) pc%deg = far_start(pc%deg, p, pc%r, pc%rate, &
           kabs*phase_spread(pc%pt, pc%ps, trad + srad), opts%tol)
    else
      pc%kind = pm_kind_touch
    end if
    ! Contact beyond shared vertices: overlap or contact points.
    if (pc%nsh.lt.3 .and. (pc%nsh.gt.0 .or. pc%r.le.opts%snap)) then
      if (pm_overlap(pc%pt, pc%ps, opts%snap)) then
        pc%kind = pm_kind_overlap
      else
        call pm_contact_points(pc%pt, pc%ps, opts%snap*dm, pc%nc, pc%cp)
        if (pc%nc.ne.0) pc%kind = pm_kind_contact
      end if
      if (pc%kind.eq.pm_kind_contact .and. pc%nsh.eq.0 .and. opts%depth.eq.0) then
        call tri_heights(pt0, ps0, n, pc%h)
        do i = 1, 3
          q(:, i) = pc%ps(:, i) - pc%h(i)*n
        end do
        if (maxval(abs(pc%h)).le.lift_eta/lift_q*dm .and. &
             pm_overlap(pc%pt, q, opts%snap)) pc%kind = pm_kind_lifted
      end if
      if (pc%kind.ge.pm_kind_overlap .and. opts%fixed_order.lt.0) pc%fixed_order = 0
    end if

! Finished
    return
  end subroutine pm_classify


!=========================================================================================
! True if pc (sphere-gap ratio rs) has no shared vertex and rs < rs_min, or one or two at
! angle < angle_min.  Common edge: face angle (180 flat).  Common vertex: least angle
! between edge rays, between ray and its projection on the other plane (if inside other
! cone), 0 if the planes' line enters both cones.

  pure logical function outside(pc, rs)
    implicit none

! Parameters
    type(pm_pair), intent(in) :: pc
    real(dp), value :: rs

! Local variables
    real(dp) :: r(3, 2, 2), nrm(3, 2), e(3), x(3), y(3), t(3), a
    integer :: i, j, l, m, s, ij(2, 2)

    outside = pc%nsh.eq.0 .and. rs.lt.rs_min
    if (pc%nsh.eq.0 .or. pc%nsh.eq.3) return
    l = 0
    do i = 1, 3
      do j = 1, 3
        if (l.lt.2 .and. dist2(pc%pt(:, i), pc%ps(:, j)).le.0.0_dp) then
          l = l + 1
          ij(:, l) = [i, j]
        end if
      end do
    end do
    a = huge(a)
    if (l.eq.2) then
      e = pc%pt(:, ij(1, 2)) - pc%pt(:, ij(1, 1))
      x = pc%pt(:, 6 - ij(1, 1) - ij(1, 2)) - pc%pt(:, ij(1, 1))
      y = pc%ps(:, 6 - ij(2, 1) - ij(2, 2)) - pc%pt(:, ij(1, 1))
      a = ang(x - dot_product(x, e)/dot_product(e, e)*e, &
           y - dot_product(y, e)/dot_product(e, e)*e)
    else if (l.eq.1) then
      do m = 1, 2
        r(:, m, 1) = pc%pt(:, mod(ij(1, 1) + m - 1, 3) + 1) - pc%pt(:, ij(1, 1))
        r(:, m, 2) = pc%ps(:, mod(ij(2, 1) + m - 1, 3) + 1) - pc%ps(:, ij(2, 1))
      end do
      nrm(:, 1) = cross3(r(:, 1, 1), r(:, 2, 1))
      nrm(:, 2) = cross3(r(:, 1, 2), r(:, 2, 2))
      do s = 1, 2
        do i = 1, 2
          a = min(a, ang(r(:, i, 1), r(:, s, 2)))
          x = nrm(:, 3 - s)
          t = r(:, i, s) - dot_product(r(:, i, s), x)/dot_product(x, x)*x
          if (cone(t, r(:, :, 3 - s))) a = min(a, ang(r(:, i, s), t))
        end do
      end do
      t = cross3(nrm(:, 1), nrm(:, 2))
      if (dot_product(t, t).gt.line_guard*dot_product(nrm(:, 1), nrm(:, 1))* &
           dot_product(nrm(:, 2), nrm(:, 2))) then
        if (cone(t, r(:, :, 1)) .and. cone(t, r(:, :, 2)) .or. &
             cone(-t, r(:, :, 1)) .and. cone(-t, r(:, :, 2))) a = 0
      end if
    end if
    outside = a.lt.angle_min

! Finished
    return

  contains

    ! Degrees between u, v.
    pure real(dp) function ang(u, v)
      real(dp), intent(in) :: u(3), v(3)

      ang = acos(max(-1.0_dp, min(1.0_dp, dot_product(u, v)/norm2(u)/norm2(v))))* &
           (45.0_dp/atan(1.0_dp))
    end function ang

    ! True if v in cone of rays w (both coefficients >= 0).
    pure logical function cone(v, w)
      real(dp), intent(in) :: v(3), w(3, 2)

      cone = dot_product(w(:, 2), w(:, 2))*dot_product(w(:, 1), v) - &
           dot_product(w(:, 1), w(:, 2))*dot_product(w(:, 2), v).ge.0.0_dp .and. &
           dot_product(w(:, 1), w(:, 1))*dot_product(w(:, 2), v) - &
           dot_product(w(:, 1), w(:, 2))*dot_product(w(:, 1), v).ge.0.0_dp
    end function cone
  end function outside


!=========================================================================================
! Far moments A, with wg G (m, m, n; 3, m, m, n), of n pairs pt(:, :, i), ps far with
! equal deg; estimates (>= conditioning floor cnd), statuses as pm_mom_pair.

  pure subroutine pm_mom_far(n, pt, ps, p, k, deg, rate, r, cnd, wg, opts, a, g, est, &
       status)
    implicit none

! Parameters
    integer, value :: n, p, deg
    real(dp), intent(in) :: pt(3, 3, n), ps(3, 3), rate(n), r(n), cnd(n)
    complex(dp), value :: k
    logical, value :: wg
    type(pm_opts), intent(in) :: opts
    complex(dp), intent(inout) :: a(:, :, :), g(:, :, :, :)
    real(dp), intent(out) :: est(n)
    integer, intent(out) :: status(n)

! Local variables
    complex(dp) :: c(1, 1, 1)
    integer :: i, l, m
    logical :: ok

    m = (p + 1)*(p + 2)/2
    c = 0
    call far_block(n, pt, ps, deg, rate, r, cnd, p, k, .false., wg, opts, a, c, g, est)
    ok = finite_block(reshape(a(1:m, 1:m, 1:n), [m*m, n]))
    if (ok .and. wg) ok = finite_block(reshape(g(:, 1:m, 1:m, 1:n), [3*m*m, n]))
    do i = 1, n
      if (est(i).ge.0.0_dp) est(i) = max(est(i), cond_eps*cnd(i))
      status(i) = finish(est(i), opts%tol)
      if (ok) cycle
      if (.not.finite_block(a(1:m, 1:m, i))) status(i) = pm_err_nonfinite_input
      do l = 1, merge(3, 0, wg)
        if (.not.finite_block(g(l, 1:m, 1:m, i))) status(i) = pm_err_nonfinite_input
      end do
    end do

! Finished
    return
  end subroutine pm_mom_far


!=========================================================================================
! Parts of T = pt0, T' = ps0, order p (pm_pair_moments of classified pair).

  pure recursive subroutine pm_mom_pair(pt0, ps0, p, k, parts, opts, a, b, c, d, est, &
       status, g, with_g)
    implicit none

! Parameters
    real(dp), intent(in) :: pt0(3, 3), ps0(3, 3)
    integer, value :: p, parts
    complex(dp), value :: k
    type(pm_opts), intent(in) :: opts
    complex(dp), intent(inout) :: a(:, :), b(:, :, :), c(:, :), d(:, :, :)
    real(dp), intent(out) :: est
    integer, intent(out) :: status
    complex(dp), intent(inout), optional :: g(:, :, :)
    logical, intent(out), optional :: with_g

! Local variables
    type(pm_pair) :: pc
    type(pm_opts) :: o
    real(dp) :: dm, cond, ct0(3), cs0(3)
    integer :: l

    est = -1.0_dp
    if (present(with_g)) with_g = .false.
    call pair_check(pt0, ps0, p, k, opts, dm, cond, status)
    if (status.ne.pm_status_ok) return
    do l = 1, 3
      ct0(l) = pt0(l, 1) + pt0(l, 2) + pt0(l, 3)
      cs0(l) = ps0(l, 1) + ps0(l, 2) + ps0(l, 3)
    end do
    call pm_classify(pt0, ps0, dm, cond, p, abs(k), pm_far_b(opts%tol), opts, ct0, cs0, &
         tri_radius(pt0), tri_radius(ps0), pc, status)
    if (status.ne.pm_status_ok) return
    o = opts
    o%fixed_order = pc%fixed_order
    call pm_pair_moments(pc, p, k, parts, o, a, b, c, d, est, status, g, with_g)

! Finished
    return
  end subroutine pm_mom_pair


!=========================================================================================
! Parts of pc, order p; est = largest estimate, >= cond_eps cond; fixed order: est = -1
! unless an (always adaptive) near block reports one.  With g: far pair wanting B, C, D
! returns G_ij = int_T N_i int_T' grad g N_j instead, with_g = .true.  With lad: edge
! ladders B (1:3), D (4:6) for pm_edge_more and composed-block estimate (contact: piece
! rung sums as b0, no ladder; not run: i = 0).

  pure recursive subroutine pm_pair_moments(pc, p, k, parts, opts, a, b, c, d, est, &
       status, g, with_g, lad)
    implicit none

! Parameters
    type(pm_pair), intent(in) :: pc
    integer, value :: p, parts
    complex(dp), value :: k
    type(pm_opts), intent(in) :: opts
    complex(dp), intent(inout) :: a(:, :), b(:, :, :), c(:, :), d(:, :, :)
    real(dp), intent(out) :: est
    integer, intent(out) :: status
    complex(dp), intent(inout), optional :: g(:, :, :)
    logical, intent(out), optional :: with_g
    type(pm_edge_ladder), intent(out), optional :: lad(6)

! Local variables
    type(pm_edge_ladder) :: el
    complex(dp), dimension(pm_max_shapes, pm_max_shapes, 1) :: a1, c1
    complex(dp) :: g1(3, pm_max_shapes, pm_max_shapes, 1)
    real(dp) :: pt(3, 3, 1), e1(1)
    integer :: l, m
    logical :: wa, wc, wg, ok, done

    est = -1.0_dp
    if (present(with_g)) with_g = .false.
    if (present(lad)) lad%i = 0
    status = pm_err_invalid_argument
    if (parts.lt.1 .or. parts.gt.15) return
    status = pm_status_ok
    m = (p + 1)*(p + 2)/2
    pt(:, :, 1) = pc%pt
    done = .false.
    if (pc%kind.eq.pm_kind_lifted) call lifted_pair(pc, p, k, parts, opts, a, b, c, d, &
         est, status, done, lad)
    if (pc%kind.eq.pm_kind_overlap) then
      call overlap_pair(pc%pt, pc%ps, p, k, parts, opts, a, b, c, d, est, status, lad)
      done = .true.
    else if ((pc%kind.eq.pm_kind_contact .or. pc%kind.eq.pm_kind_lifted) .and. &
         .not.done) then
      call contact_pair(pc%pt, pc%ps, p, k, parts, pc%nc, pc%cp, opts, a, b, c, d, est, &
           status, done, lad)
    end if
    if (done) then
      if (present(lad)) then
        do l = 1, 3
          lad(l)%b(1:m, 1:m) = b(1:m, 1:m, l)
          lad(l + 3)%b(1:m, 1:m) = transpose(d(1:m, 1:m, l))
        end do
      end if
      if ((status.eq.pm_status_ok .or. status.eq.pm_err_tolerance_not_met) .and. &
           est.ge.0.0_dp) then
        est = max(est, cond_eps*pc%cond)
        status = finish(est, opts%tol)
      end if
      return
    end if
    wa = iand(parts, pm_mom_a).ne.0
    wc = iand(parts, pm_mom_c).ne.0
    wg = present(g) .and. pc%kind.eq.pm_kind_far .and. &
         iand(parts, pm_mom_b + pm_mom_c + pm_mom_d).ne.0
    if (present(with_g)) with_g = wg

    est = merge(-1.0_dp, 0.0_dp, opts%fixed_order.gt.0)
    if (pc%kind.eq.pm_kind_far .and. (wg .or. wa .or. wc)) then
      call far_block(1, pt, pc%ps, pc%deg, [pc%rate], [pc%r], [pc%cond], p, k, &
           wc .and. .not.wg, wg, opts, a1, c1, g1, e1)
      est = e1(1)
      a(1:m, 1:m) = a1(1:m, 1:m, 1)
      if (wc .and. .not.wg) c(1:m, 1:m) = c1(1:m, 1:m, 1)
      if (wg) g(:, 1:m, 1:m) = g1(:, 1:m, 1:m, 1)
    else if (wa .or. wc) then
      call pair_block(pc%nsh.eq.0, pc%pt, pc%ps, p, k, wa, wc, opts, a, c, est)
    end if
    do l = 1, 3
      if (iand(parts, pm_mom_b).ne.0 .and. .not.wg) then
        call edge_start(pc%pt, l, pc%ps, p, k, pc%cond, opts, el)
        call edge_run(pc%pt, pc%ps, p, k, opts, 0, el)
        b(1:m, 1:m, l) = el%b(1:m, 1:m)
        if (present(lad)) lad(l) = el
        est = max(est, el%est)
      end if
      if (iand(parts, pm_mom_d).ne.0 .and. .not.wg) then
        call edge_start(pc%ps, l, pc%pt, p, k, pc%cond, opts, el)
        call edge_run(pc%ps, pc%pt, p, k, opts, 0, el)
        d(1:m, 1:m, l) = transpose(el%b(1:m, 1:m))
        if (present(lad)) lad(l + 3) = el
        est = max(est, el%est)
      end if
    end do
    if (est.ge.0.0_dp) est = max(est, cond_eps*pc%cond)
    status = finish(est, opts%tol)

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
! Takes edge ladders lad at least one rung further, then until change <= opts%tol;
! lad(1:3) pt edges vs ps (B), lad(4:6) ps edges vs pt (D); no rungs (contact): unchanged.

  pure subroutine pm_edge_more(pc, p, k, opts, lad)
    implicit none

! Parameters
    type(pm_pair), intent(in) :: pc
    integer, value :: p
    complex(dp), value :: k
    type(pm_opts), intent(in) :: opts
    type(pm_edge_ladder), intent(inout) :: lad(6)

! Local variables
    integer :: l

    do l = 1, 3
      if (lad(l)%i.gt.0) call edge_run(pc%pt, pc%ps, p, k, opts, 1, lad(l))
      if (lad(l + 3)%i.gt.0) call edge_run(pc%ps, pc%pt, p, k, opts, 1, lad(l + 3))
    end do

! Finished
    return
  end subroutine pm_edge_more


!=========================================================================================
! Input status: 1 <= p <= 3, valid options, finite k, triangles pt, ps,
! |k| dm <= max_kdiam; dm larger diameter, cond larger conditioning.

  pure subroutine pair_check(pt, ps, p, k, opts, dm, cond, status)
    implicit none

! Parameters
    real(dp), intent(in) :: pt(3, 3), ps(3, 3)
    integer, value :: p
    complex(dp), value :: k
    type(pm_opts), intent(in) :: opts
    real(dp), intent(out) :: dm, cond
    integer, intent(out) :: status

! Local variables
    real(dp) :: d, c

    dm = 0
    cond = 0
    status = pm_err_invalid_argument
    if (p.lt.1 .or. p.gt.3 .or. .not.opts_ok(opts)) return
    status = pm_err_nonfinite_input
    if (.not.(ieee_is_finite(real(k)) .and. ieee_is_finite(aimag(k)))) return
    call tri_check(pt, dm, cond, status)
    if (status.eq.pm_status_ok) call tri_check(ps, d, c, status)
    if (status.ne.pm_status_ok) return
    dm = max(dm, d)
    cond = max(cond, c)
    if (abs(k)*dm.gt.max_kdiam) status = pm_err_invalid_argument

! Finished
    return
  end subroutine pair_check


!=========================================================================================
! True if all z finite.

  pure logical function finite_block(z)
    implicit none

! Parameters
    complex(dp), intent(in) :: z(:, :)

    finite_block = all(ieee_is_finite(real(z))) .and. all(ieee_is_finite(aimag(z)))

! Finished
    return
  end function finite_block


!=========================================================================================
! Contact at nc points cp beyond shared vertices: both triangles split there into pieces
! (pieces_pair does the rest).  nc < 0 (> pm_max_contacts) reported as overlapping;
! done false if no split.

  pure recursive subroutine contact_pair(pt, ps, p, k, parts, nc, cp, opts, a, b, c, d, &
       est, status, done, lad)
    implicit none

! Parameters
    real(dp), intent(in) :: pt(3, 3), ps(3, 3), cp(3, pm_max_contacts)
    integer, value :: p, parts, nc
    complex(dp), value :: k
    type(pm_opts), intent(in) :: opts
    complex(dp), intent(inout) :: a(:, :), b(:, :, :), c(:, :), d(:, :, :)
    real(dp), intent(out) :: est
    integer, intent(out) :: status
    logical, intent(out) :: done
    type(pm_edge_ladder), intent(inout), optional :: lad(6)

! Local variables
    real(dp), dimension(3, 3 + pm_max_contacts) :: xt, xs, lt, ls
    integer :: st(3, pm_max_pieces), ss(3, pm_max_pieces), nt, ns

    est = -1.0_dp
    status = pm_err_overlapping
    done = .true.
    if (nc.lt.0) return
    xt(:, 1:3) = pt
    xt(:, 4:3 + nc) = cp(:, 1:nc)
    xs(:, 1:3) = ps
    xs(:, 4:3 + nc) = cp(:, 1:nc)
    call pm_split(pt, nc, cp, opts%snap, nt, st, lt)
    call pm_split(ps, nc, cp, opts%snap, ns, ss, ls)
    done = nt.gt.1 .or. ns.gt.1
    if (.not.done) return
    call pieces_pair(p, k, parts, nt, st, lt, xt, ns, ss, ls, xs, opts, a, b, c, d, est, &
         status, lad)

! Finished
    return
  end subroutine contact_pair


!=========================================================================================
! Lifted pair: ps at heights h (<= lift_eta/lift_q of dm) over pt plane (normal n), moved
! onto it (q), lifted to h L, L = lift_eta dm/max|h|, and to h L/lift_q.
! A, B, D linear in the lift to O(eta^2 log eta), C from -J/2 (jump_moments):
! X = X0 + (X(L) - X0)/L, X0 overlap route (C0 = -J/2), X(L) near route at a quarter of
! L max(tol, est0).  est = max of est0, est(L)/L, slope change (X(L) - X0)/L from L/lift_q
! to L times max(lift_q/(lift_q - 1), log L/log lift_q) (h log h slope).  With lad: b0 of
! overlap route moved by slope at L/lift_q.  Not done if a route fails or ps at h L/lift_q
! is thin (pm_near_thin; ray moments cost more than contact route).  fixed_order 0: result
! above tol yields to one-split contact route if its est is smaller.  Out of line to keep
! pm_pair_moments frame.

  pure recursive subroutine lifted_pair(pc, p, k, parts, opts, a, b, c, d, est, status, &
       done, lad)
    implicit none
!GCC$ ATTRIBUTES noinline :: lifted_pair

! Parameters
    type(pm_pair), intent(in) :: pc
    integer, value :: p, parts
    complex(dp), value :: k
    type(pm_opts), intent(in) :: opts
    complex(dp), intent(inout) :: a(:, :), b(:, :, :), c(:, :), d(:, :, :)
    real(dp), intent(out) :: est
    integer, intent(out) :: status
    logical, intent(out) :: done
    type(pm_edge_ladder), intent(inout), optional :: lad(6)

! Local variables
    complex(dp), dimension((p + 1)*(p + 2)/2, (p + 1)*(p + 2)/2, 2) :: al, cl
    complex(dp), dimension((p + 1)*(p + 2)/2, (p + 1)*(p + 2)/2, 3, 2) :: bl, dl
    real(dp) :: n(3), q(3, 3), lam(2), e(2), e0, ch(4), sz(4)
    type(pm_pair) :: pl
    type(pm_opts) :: o
    integer :: i, l, m, s, xp
    logical :: w(4)

    done = .false.
    est = -1.0_dp
    m = (p + 1)*(p + 2)/2
    w = [(iand(parts, 2**l).ne.0, l = 0, 3)]
    n = tri_normal(pc%pt)
    do i = 1, 3
      q(:, i) = pc%ps(:, i) - pc%h(i)*n
    end do
    lam(1) = lift_eta*pc%dm/maxval(abs(pc%h))
    lam(2) = lam(1)/lift_q
    status = pm_status_ok
    pl = pc
    do l = 1, 3
      pl%ps(:, l) = q(:, l) + (lam(2)*pc%h(l))*n
    end do
    if (pm_near_thin(pc%pt, pl%ps, p, k, min(0.25_dp*lam(2)*opts%tol, 1.0e-4_dp))) return
    xp = iand(parts, not(pm_mom_c))
    e0 = 0
    o = opts
    pl%ps = q
    pl%kind = pm_kind_overlap
    if (xp.ne.0) call pm_pair_moments(pl, p, k, xp, o, a, b, c, d, e0, status, lad=lad)
    if (status.ne.pm_status_ok .and. status.ne.pm_err_tolerance_not_met) return
    if (w(3)) then
      call jump_moments(pc%pt, q, pc%ps, n, pc%h, p, opts%snap, c)
      c(1:m, 1:m) = -0.5_dp*c(1:m, 1:m)
    end if
    pl%kind = pm_kind_near
    do i = 1, 2
      o%tol = min(0.25_dp*lam(i)*max(opts%tol, e0), 1.0e-4_dp)
      do l = 1, 3
        pl%ps(:, l) = q(:, l) + (lam(i)*pc%h(l))*n
      end do
      call pm_pair_moments(pl, p, k, parts, o, al(:, :, i), bl(:, :, :, i), cl(:, :, i), &
           dl(:, :, :, i), e(i), status)
      if (status.ne.pm_status_ok .and. status.ne.pm_err_tolerance_not_met) return
      if (w(1)) al(1:m, 1:m, i) = (al(1:m, 1:m, i) - a(1:m, 1:m))/lam(i)
      if (w(2)) bl(1:m, 1:m, :, i) = (bl(1:m, 1:m, :, i) - b(1:m, 1:m, :))/lam(i)
      if (w(3)) cl(1:m, 1:m, i) = (cl(1:m, 1:m, i) - c(1:m, 1:m))/lam(i)
      if (w(4)) dl(1:m, 1:m, :, i) = (dl(1:m, 1:m, :, i) - d(1:m, 1:m, :))/lam(i)
    end do
    ch = 0
    sz = tiny(1.0_dp)
    if (w(1)) then
      a(1:m, 1:m) = a(1:m, 1:m) + al(1:m, 1:m, 1)
      ch(1) = sum(mag(al(1:m, 1:m, 1) - al(1:m, 1:m, 2)))
      sz(1) = sum(mag(a(1:m, 1:m)))
    end if
    if (w(2)) then
      b(1:m, 1:m, :) = b(1:m, 1:m, :) + bl(1:m, 1:m, :, 1)
      ch(2) = sum(mag(bl(1:m, 1:m, :, 1) - bl(1:m, 1:m, :, 2)))
      sz(2) = sum(mag(b(1:m, 1:m, :)))
    end if
    if (w(3)) then
      c(1:m, 1:m) = c(1:m, 1:m) + cl(1:m, 1:m, 1)
      ch(3) = sum(mag(cl(1:m, 1:m, 1) - cl(1:m, 1:m, 2)))
      sz(3) = max(sum(mag(c(1:m, 1:m))), 1.0e-3_dp*sz(1)/pc%dm)
    end if
    if (w(4)) then
      d(1:m, 1:m, :) = d(1:m, 1:m, :) + dl(1:m, 1:m, :, 1)
      ch(4) = sum(mag(dl(1:m, 1:m, :, 1) - dl(1:m, 1:m, :, 2)))
      sz(4) = sum(mag(d(1:m, 1:m, :)))
    end if
    if (present(lad)) then
      do l = 1, 3
        if (w(2)) lad(l)%b0(1:m, 1:m) = lad(l)%b0(1:m, 1:m) + bl(1:m, 1:m, l, 2)
        if (w(4)) lad(l + 3)%b0(1:m, 1:m) = lad(l + 3)%b0(1:m, 1:m) + &
             transpose(dl(1:m, 1:m, l, 2))
      end do
    end if
    if (opts%fixed_order.le.0) est = max(e0, e(1)/lam(1), e(2)/lam(2), &
         max(lift_q/(lift_q - 1), log(lam(1))/log(lift_q))*maxval(ch/sz, mask=w))
    status = finish(est, opts%tol)
    done = .true.
    if (status.eq.pm_status_ok .or. opts%fixed_order.ne.0) return
    if (w(1)) al(1:m, 1:m, 1) = a(1:m, 1:m)
    if (w(2)) bl(1:m, 1:m, :, 1) = b(1:m, 1:m, :)
    if (w(3)) cl(1:m, 1:m, 1) = c(1:m, 1:m)
    if (w(4)) dl(1:m, 1:m, :, 1) = d(1:m, 1:m, :)
    if (present(lad)) then
      do l = 1, 3
        if (w(2)) bl(1:m, 1:m, l, 2) = lad(l)%b0(1:m, 1:m)
        if (w(4)) dl(1:m, 1:m, l, 2) = lad(l + 3)%b0(1:m, 1:m)
      end do
    end if
    o = opts
    o%depth = piece_depth - 1
    pl = pc
    pl%kind = pm_kind_contact
    call pm_pair_moments(pl, p, k, parts, o, a, b, c, d, e(1), s, lad=lad)
    if ((s.eq.pm_status_ok .or. s.eq.pm_err_tolerance_not_met) .and. e(1).lt.est) then
      est = e(1)
      status = s
      return
    end if
    if (w(1)) a(1:m, 1:m) = al(1:m, 1:m, 1)
    if (w(2)) b(1:m, 1:m, :) = bl(1:m, 1:m, :, 1)
    if (w(3)) c(1:m, 1:m) = cl(1:m, 1:m, 1)
    if (w(4)) d(1:m, 1:m, :) = dl(1:m, 1:m, :, 1)
    if (present(lad)) then
      do l = 1, 3
        if (w(2)) lad(l)%b0(1:m, 1:m) = bl(1:m, 1:m, l, 2)
        if (w(4)) lad(l + 3)%b0(1:m, 1:m) = dl(1:m, 1:m, l, 2)
      end do
    end if

! Finished
    return
  end subroutine lifted_pair


!=========================================================================================
! j = sign(n.n') int_P sign(h) N_i N'_j, P = overlap of pt and projection q of ps onto pt
! plane (unit normal n, heights h); per piece: two-vertex-sign part, corner cut where h
! = 0 at the third, lone vertex twice with its sign; degree-2p rule.  0 if P degenerate.

  pure subroutine jump_moments(pt, q, ps, n, h, p, tol, j)
    implicit none

! Parameters
    real(dp), intent(in) :: pt(3, 3), q(3, 3), ps(3, 3), n(3), h(3)
    integer, value :: p
    real(dp), value :: tol
    complex(dp), intent(out) :: j(:, :)

! Local variables
    real(dp) :: x(3, 6), lt(3, 3 + pm_max_contacts), ls(3, 3 + pm_max_contacts)
    real(dp) :: bq(3, 16), wq(16), vt(pm_max_shapes), vs(pm_max_shapes), g(3, 3), hv(3)
    real(dp) :: mu(3), a2, w, f(2)
    integer :: st(3, pm_max_pieces), ss(3, pm_max_pieces), nq, ntp, nsp, rd, nr, ist
    integer :: i, i0, l, r, r1, r2, t, part, m, v(3)

    m = (p + 1)*(p + 2)/2
    j(1:m, 1:m) = 0
    call pm_overlap_pieces(pt, q, tol, nq, x, ntp, st, lt, nsp, ss, ls)
    if (nq.lt.3) return
    call pm_tri_dunavant(2*p, rd, nr, bq, wq, ist)
    do i = 1, nq - 2
      v = st(:, i)
      a2 = norm2(cross3(x(:, v(2) - 3) - x(:, v(1) - 3), x(:, v(3) - 3) - x(:, v(1) - 3)))
      hv = matmul(h, ls(:, v))
      t = count(hv.lt.0)
      do part = 1, merge(2, 1, t.eq.1 .or. t.eq.2)
        g = 0
        do r = 1, 3
          g(r, r) = 1
        end do
        w = merge(1.0_dp, -1.0_dp, t.le.1)
        if (part.eq.2) then
          ! Constant value: ifx 2026.1 errs on findloc with a variable logical.
          i0 = findloc((hv.lt.0) .eqv. (t.eq.1), .true., dim=1)
          r1 = mod(i0, 3) + 1
          r2 = mod(r1, 3) + 1
          f = hv(i0)/(hv(i0) - hv([r1, r2]))
          g = 0
          g(i0, :) = [1.0_dp, 1 - f(1), 1 - f(2)]
          g(r1, 2) = f(1)
          g(r2, 3) = f(2)
          w = merge(-2.0_dp, 2.0_dp, t.eq.1)*f(1)*f(2)
        end if
        do r = 1, nr
          mu = matmul(g, bq(:, r))
          call pm_shape_eval(p, matmul(lt(:, v), mu), vt, ist)
          call pm_shape_eval(p, matmul(ls(:, v), mu), vs, ist)
          do l = 1, m
            j(1:m, l) = j(1:m, l) + (0.5_dp*a2*w*wq(r)*vs(l))*vt(1:m)
          end do
        end do
      end do
    end do
    j(1:m, 1:m) = sign(1.0_dp, dot_product(n, tri_normal(ps)))*j(1:m, 1:m)

! Finished
    return
  end subroutine jump_moments


!=========================================================================================
! Coplanar overlapping pair via arrangement pieces (pm_overlap_pieces); C = 0;
! pm_err_overlapping if overlap degenerate.

  pure recursive subroutine overlap_pair(pt, ps, p, k, parts, opts, a, b, c, d, est, &
       status, lad)
    implicit none

! Parameters
    real(dp), intent(in) :: pt(3, 3), ps(3, 3)
    integer, value :: p, parts
    complex(dp), value :: k
    type(pm_opts), intent(in) :: opts
    complex(dp), intent(inout) :: a(:, :), b(:, :, :), c(:, :), d(:, :, :)
    real(dp), intent(out) :: est
    integer, intent(out) :: status
    type(pm_edge_ladder), intent(inout), optional :: lad(6)

! Local variables
    real(dp), dimension(3, 3 + pm_max_contacts) :: xt, xs, lt, ls
    real(dp) :: q(3, 6)
    integer :: st(3, pm_max_pieces), ss(3, pm_max_pieces), nt, ns, nq

    status = pm_err_overlapping
    est = -1.0_dp
    call pm_overlap_pieces(pt, ps, opts%snap, nq, q, nt, st, lt, ns, ss, ls)
    if (nq.lt.3) return
    xt(:, 1:3) = pt
    xt(:, 4:3 + nq) = q(:, 1:nq)
    xs(:, 1:3) = ps
    xs(:, 4:3 + nq) = q(:, 1:nq)
    if (iand(parts, pm_mom_c).ne.0) c(1:(p + 1)*(p + 2)/2, 1:(p + 1)*(p + 2)/2) = 0
    call pieces_pair(p, k, iand(parts, not(pm_mom_c)), nt, st, lt, xt, ns, ss, ls, xs, &
         opts, a, b, c, d, est, status, lad)

! Finished
    return
  end subroutine overlap_pair


!=========================================================================================
! Pair moments from pieces (index triples st, ss into xt, xs; barycentrics lt, ls):
! piece-pair moments mapped by parent shapes (N_i = sum_k N_i(node k) N'_k) and summed;
! B, D from sub-edges on parent edges.  est = max over A, B, C, D of summed absolute piece
! changes over size of sum (family below 1e-3 of all judged at that scale).  Piece pair
! without result (change > 1 or non-finite) left out; its reach |T_a| |T_b|/d (d >=
! larger diameter; edge length for |T_a|) counted as change.  With lad: lad(1:3)%b0,
! lad(4:6)%b0 get B, D summed from previous piece rungs.  At piece_depth: no split,
! status 5, est 2.

  pure recursive subroutine pieces_pair(p, k, parts, nt, st, lt, xt, ns, ss, ls, xs, &
       opts, a, b, c, d, est, status, lad)
    implicit none

! Parameters
    integer, value :: p, parts, nt, ns
    complex(dp), value :: k
    integer, intent(in) :: st(3, pm_max_pieces), ss(3, pm_max_pieces)
    real(dp), intent(in), dimension(3, 3 + pm_max_contacts) :: lt, xt, ls, xs
    type(pm_opts), intent(in) :: opts
    complex(dp), intent(inout) :: a(:, :), b(:, :, :), c(:, :), d(:, :, :)
    real(dp), intent(out) :: est
    integer, intent(out) :: status
    type(pm_edge_ladder), intent(inout), optional :: lad(6)

! Local variables
    real(dp) :: mt(pm_max_shapes, pm_max_shapes, pm_max_pieces)
    real(dp) :: ms(pm_max_shapes, pm_max_shapes, pm_max_pieces)
    real(dp) :: ta(3, 3), tb(3, 3), qa(3, 3), qb(3, 3), e, ea(4), sz(4), dist, ab(2), cnd
    complex(dp), dimension(pm_max_shapes, pm_max_shapes) :: wa, wc, w
    complex(dp), dimension(pm_max_shapes, pm_max_shapes, 3) :: wb, wd, b0, d0
    type(pm_edge_ladder) :: el
    type(pm_opts) :: o
    integer :: ia, ib, l, ll, m, nsh, sub

    if (opts%depth.ge.piece_depth) then
      status = pm_err_tolerance_not_met
      est = 2
      return
    end if
    o = opts
    o%depth = opts%depth + 1
    m = (p + 1)*(p + 2)/2
    call shape_matrix(p, m, nt, st, lt, mt)
    call shape_matrix(p, m, ns, ss, ls, ms)
    sub = iand(parts, pm_mom_a + pm_mom_c)
    if (iand(parts, pm_mom_a).ne.0) a(1:m, 1:m) = 0
    if (iand(parts, pm_mom_b).ne.0) b(1:m, 1:m, :) = 0
    if (iand(parts, pm_mom_c).ne.0) c(1:m, 1:m) = 0
    if (iand(parts, pm_mom_d).ne.0) d(1:m, 1:m, :) = 0
    b0 = 0
    d0 = 0
    ea = 0
    est = -1.0_dp
    status = pm_status_ok
    do ia = 1, nt
      ta = xt(:, st(:, ia))
      ab(1) = 0.5_dp*norm2(cross3(ta(:, 2) - ta(:, 1), ta(:, 3) - ta(:, 1)))
      do ib = 1, ns
        tb = xs(:, ss(:, ib))
        ab(2) = 0.5_dp*norm2(cross3(tb(:, 2) - tb(:, 1), tb(:, 3) - tb(:, 1)))
        dist = max(tri_dist(ta, tb), tri_diam(ta), tri_diam(tb))
        cnd = max(tri_diam(ta)**2/(2*ab(1)), tri_diam(tb)**2/(2*ab(2)))
        if (sub.ne.0) then
          call pm_mom_pair(ta, tb, p, k, sub, o, wa, wb, wc, wd, e, status)
          if (status.eq.pm_err_nonfinite_input) e = 2
          if (status.ne.pm_status_ok .and. status.ne.pm_err_tolerance_not_met .and. &
               status.ne.pm_err_nonfinite_input) return
          if (e.gt.1) then
            ea(1) = ea(1) + ab(1)*ab(2)/dist
            ea(3) = ea(3) + ab(1)*ab(2)/(dist*dist)
          else
            if (iand(parts, pm_mom_a).ne.0) then
              call add_mapped(m, mt(:, :, ia), wa, ms(:, :, ib), a)
              ea(1) = ea(1) + e*sum(abs(wa(1:m, 1:m)))
            end if
            if (iand(parts, pm_mom_c).ne.0) then
              call add_mapped(m, mt(:, :, ia), wc, ms(:, :, ib), c)
              ea(3) = ea(3) + e*sum(abs(wc(1:m, 1:m)))
            end if
          end if
        end if
        do ll = 1, 3
          qa(:, ll) = ta(:, ll) - tb(:, 1)
          qb(:, ll) = tb(:, ll) - tb(:, 1)
        end do
        call snap_pair(qa, qb, opts%snap*max(tri_diam(ta), tri_diam(tb)), nsh)
        ! Piece edge ll on parent edge l if both ends have lam(l) = 0.
        do ll = 1, 3
          if (iand(parts, pm_mom_b).ne.0) then
            l = parent_edge(lt(:, st(mod(ll, 3) + 1, ia)), &
                 lt(:, st(mod(ll + 1, 3) + 1, ia)))
            if (l.gt.0) then
              call edge_start(qa, ll, qb, p, k, cnd, opts, el)
              call edge_run(qa, qb, p, k, opts, 0, el)
              w(1:m, 1:m) = el%b(1:m, 1:m)
              e = el%est
              if (.not.finite_block(w(1:m, 1:m))) e = 2
              if (e.gt.1) then
                ea(2) = ea(2) + ab(2)/dist* &
                     norm2(qa(:, mod(ll, 3) + 1) - qa(:, mod(ll + 1, 3) + 1))
              else
                ea(2) = ea(2) + e*sum(abs(w(1:m, 1:m)))
                call add_mapped(m, mt(:, :, ia), w, ms(:, :, ib), b(:, :, l))
                if (present(lad)) call add_mapped(m, mt(:, :, ia), el%b0, ms(:, :, ib), &
                     b0(:, :, l))
              end if
            end if
          end if
          if (iand(parts, pm_mom_d).ne.0) then
            l = parent_edge(ls(:, ss(mod(ll, 3) + 1, ib)), &
                 ls(:, ss(mod(ll + 1, 3) + 1, ib)))
            if (l.gt.0) then
              call edge_start(qb, ll, qa, p, k, cnd, opts, el)
              call edge_run(qb, qa, p, k, opts, 0, el)
              w(1:m, 1:m) = el%b(1:m, 1:m)
              e = el%est
              if (.not.finite_block(w(1:m, 1:m))) e = 2
              if (e.gt.1) then
                ea(4) = ea(4) + ab(1)/dist* &
                     norm2(qb(:, mod(ll, 3) + 1) - qb(:, mod(ll + 1, 3) + 1))
              else
                ea(4) = ea(4) + e*sum(abs(w(1:m, 1:m)))
                w(1:m, 1:m) = transpose(w(1:m, 1:m))
                call add_mapped(m, mt(:, :, ia), w, ms(:, :, ib), d(:, :, l))
                if (present(lad)) then
                  w(1:m, 1:m) = transpose(el%b0(1:m, 1:m))
                  call add_mapped(m, mt(:, :, ia), w, ms(:, :, ib), d0(:, :, l))
                end if
              end if
            end if
          end if
        end do
      end do
    end do
    if (opts%fixed_order.eq.0) then
      ! Wanted families only, none for C alone of an overlap (C null; others unwritten);
      ! C at least at pair scale.
      sz = tiny(1.0_dp)
      if (iand(parts, pm_mom_a).ne.0) sz(1) = sum(mag(a(1:m, 1:m)))
      if (iand(parts, pm_mom_b).ne.0) sz(2) = sum(mag(b(1:m, 1:m, :)))
      if (iand(parts, pm_mom_c).ne.0) sz(3) = max(sum(mag(c(1:m, 1:m))), &
           1.0e-3_dp*sz(1)/max(tri_diam(xt(:, 1:3)), tri_diam(xs(:, 1:3))))
      if (iand(parts, pm_mom_d).ne.0) sz(4) = sum(mag(d(1:m, 1:m, :)))
      est = max(0.0_dp, maxval(ea/sz, mask=[(iand(parts, 2**l).ne.0, l = 0, 3)]))
    end if
    status = finish(est, opts%tol)
    do l = 1, 3
      if (iand(parts, pm_mom_b).ne.0) then
        if (.not.finite_block(b(1:m, 1:m, l))) status = pm_err_nonfinite_input
      end if
      if (iand(parts, pm_mom_d).ne.0) then
        if (.not.finite_block(d(1:m, 1:m, l))) status = pm_err_nonfinite_input
      end if
      if (present(lad)) then
        lad(l)%b0 = b0(:, :, l)
        lad(l + 3)%b0 = transpose(d0(:, :, l))
      end if
    end do

! Finished
    return
  end subroutine pieces_pair


!=========================================================================================
! mat(i, j, ia) = parent N_i at node j of piece ia; pieces sub, vertex barycentrics lam.

  pure subroutine shape_matrix(p, m, n, sub, lam, mat)
    implicit none

! Parameters
    integer, value :: p, m, n
    integer, intent(in) :: sub(3, pm_max_pieces)
    real(dp), intent(in) :: lam(3, 3 + pm_max_contacts)
    real(dp), intent(out) :: mat(pm_max_shapes, pm_max_shapes, pm_max_pieces)

! Local variables
    real(dp) :: bary(3), vals(pm_max_shapes)
    integer :: abc(3, pm_max_shapes), ia, j, st

    call pm_shape_nodes(p, abc, st)
    do ia = 1, n
      do j = 1, m
        bary = matmul(lam(:, sub(:, ia)), real(abc(:, j), dp)/p)
        call pm_shape_eval(p, bary, vals, st)
        mat(1:m, j, ia) = vals(1:m)
      end do
    end do

! Finished
    return
  end subroutine shape_matrix


!=========================================================================================
! z = z + mt w ms^T, first m shapes.

  pure subroutine add_mapped(m, mt, w, ms, z)
    implicit none

! Parameters
    integer, value :: m
    real(dp), intent(in) :: mt(:, :), ms(:, :)
    complex(dp), intent(in) :: w(:, :)
    complex(dp), intent(inout) :: z(:, :)

! Local variables
    complex(dp) :: t(pm_max_shapes, pm_max_shapes)
    integer :: i, j

    do j = 1, m
      do i = 1, m
        t(i, j) = sum(w(i, 1:m)*ms(j, 1:m))
      end do
    end do
    do j = 1, m
      do i = 1, m
        z(i, j) = z(i, j) + sum(mt(i, 1:m)*t(1:m, j))
      end do
    end do

! Finished
    return
  end subroutine add_mapped


!=========================================================================================
! Parent edge l (opposite vertex l) holding both points l1, l2, else 0.

  pure integer function parent_edge(l1, l2)
    implicit none

! Parameters
    real(dp), intent(in) :: l1(3), l2(3)

    parent_edge = findloc(l1.le.0 .and. l2.le.0, .true., 1)

! Finished
    return
  end function parent_edge


!=========================================================================================
! pm_status_ok if est <= tol, else pm_err_tolerance_not_met.

  pure integer function finish(est, tol)
    implicit none

! Parameters
    real(dp), value :: est, tol

    finish = pm_status_ok
    if (.not.(est.le.tol)) finish = pm_err_tolerance_not_met

! Finished
    return
  end function finish


!=========================================================================================
! opts%fixed_order if positive, else n.

  pure integer function fixed_or(opts, n)
    implicit none

! Parameters
    type(pm_opts), intent(in) :: opts
    integer, value :: n

    fixed_or = merge(opts%fixed_order, n, opts%fixed_order.gt.0)

! Finished
    return
  end function fixed_or


!=========================================================================================
! Start index in gauss_orders: 1 + count of 1e-4, 1e-6, ..., 1e-12 above tol.

  pure integer function first_order(tol)
    implicit none

! Parameters
    real(dp), value :: tol

    first_order = count(tol.lt.[1.0e-4_dp, 1.0e-6_dp, 1.0e-8_dp, 1.0e-10_dp, &
         1.0e-12_dp]) + 1

! Finished
    return
  end function first_order


!=========================================================================================
! Touching order i for tol: model n1 for i = 1, then n1 + 2**(i-1) - 1, max touch_max.

  pure integer function touch_order(tol, i)
    implicit none

! Parameters
    real(dp), value :: tol
    integer, value :: i

    touch_order = max(3, ceiling(4 + (log10(1/tol) - touch_c)/touch_slope))
    touch_order = min(touch_max, touch_order + 2**(i - 1) - 1)

! Finished
    return
  end function touch_order


!=========================================================================================
! |z| = sqrt(re^2 + im^2); within an ulp of hypot, no call.

  elemental real(dp) function mag(z)
    implicit none

! Parameters
    complex(dp), intent(in) :: z

    mag = sqrt(real(z, dp)**2 + aimag(z)**2)

! Finished
    return
  end function mag


!=========================================================================================
! Max relative change of wanted families, leading m x m block: x (A) at scale sum|x1|,
! y (C, null if coplanar) at least 1e-3 sum|x1|/dm (C has one length power less); huge
! if non-finite.

  pure real(dp) function rel_change(x1, x0, y1, y0, m, wx, wy, dm)
    implicit none

! Parameters
    complex(dp), intent(in) :: x1(:, :), x0(:, :), y1(:, :), y0(:, :)
    integer, value :: m
    logical, value :: wx, wy
    real(dp), value :: dm

! Local variables
    real(dp) :: dx

    dx = max(sum(mag(x1(1:m, 1:m))), tiny(1.0_dp))
    rel_change = 0.0_dp
    if (wx) rel_change = sum(mag(x1(1:m, 1:m) - x0(1:m, 1:m)))/dx
    if (wy) rel_change = max(rel_change, sum(mag(y1(1:m, 1:m) - y0(1:m, 1:m)))/ &
         max(sum(mag(y1(1:m, 1:m))), 0.001_dp*dx/dm))
    if (.not.ieee_is_finite(rel_change)) rel_change = huge(1.0_dp)

! Finished
    return
  end function rel_change


!=========================================================================================
! A, C (wa, wc) of near (pm_near_tri) or touching (pm_touch_tri) pair over touch_order
! until est <= tol (fixed order: est = -1, tol trusted).  A always judged; near pair
! reports at least its potential floor.

  pure subroutine pair_block(near, pt, ps, p, k, wa, wc, opts, a, c, est)
    implicit none

! Parameters
    logical, value :: near
    real(dp), intent(in) :: pt(3, 3), ps(3, 3)
    integer, value :: p
    complex(dp), value :: k
    logical, value :: wa, wc
    type(pm_opts), intent(in) :: opts
    complex(dp), intent(inout) :: a(:, :), c(:, :)
    real(dp), intent(out) :: est

! Local variables
    complex(dp) :: a0(pm_max_shapes, pm_max_shapes), c0(pm_max_shapes, pm_max_shapes)
    complex(dp) :: a1(pm_max_shapes, pm_max_shapes), c1(pm_max_shapes, pm_max_shapes)
    real(dp) :: er
    integer :: i, m

    m = (p + 1)*(p + 2)/2
    est = -1.0_dp
    i = 1
    call tri_eval(near, pt, ps, p, k, opts%tol, &
         fixed_or(opts, touch_order(opts%tol, 1)), wc, a1, c1, er)
    do while (opts%fixed_order.eq.0 .and. touch_order(opts%tol, i).lt.touch_max)
      a0 = a1
      c0 = c1
      i = i + 1
      call tri_eval(near, pt, ps, p, k, opts%tol, touch_order(opts%tol, i), wc, a1, c1, &
           er)
      est = rel_change(a1, a0, c1, c0, m, .true., wc, max(tri_diam(pt), tri_diam(ps)))
      if (est.le.opts%tol) exit
    end do
    if (opts%fixed_order.lt.0) est = opts%tol
    if (near .and. opts%fixed_order.le.0) then
      est = max(est, er, pm_near_floor(pt, ps, p, k, opts%tol))
    end if
    if (wa) a(1:m, 1:m) = a1(1:m, 1:m)
    if (wc) c(1:m, 1:m) = c1(1:m, 1:m)

! Finished
    return
  end subroutine pair_block


!=========================================================================================
! A, C at base order n, near or touching rules.

  pure subroutine tri_eval(near, pt, ps, p, k, tol, n, wc, a, c, er)
    implicit none

! Parameters
    logical, value :: near
    real(dp), intent(in) :: pt(3, 3), ps(3, 3)
    integer, value :: p
    complex(dp), value :: k
    real(dp), value :: tol
    integer, value :: n
    logical, value :: wc
    complex(dp), intent(inout) :: a(:, :), c(:, :)
    real(dp), intent(out) :: er

    er = 0
    if (near) then
      call pm_near_tri(pt, ps, p, k, tol, n, wc, a, c, er)
    else
      call pm_touch_tri(pt, ps, p, k, n, wc, a, c)
    end if

! Finished
    return
  end subroutine tri_eval


!=========================================================================================
! A, C (wc), G (wg) of n far pairs pt(:, :, i), ps; degree deg (adaptive start), rate(i),
! ratio r(i), conditioning cnd(i); a, c (m, m, n), g (3, m, m, n).  Ladder: rule of deg
! (>= 2p + 2) against rule two below (below far_guard: after guard rung from rule below
! that), then up two degrees per step.  Pair exits when far_est <= tol or at
! pm_far_maxdeg; fixed order: est = -1.  Last two changes used, so chance agreement
! cannot end the ladder.  A always judged; G as one family.

  pure subroutine far_block(n, pt, ps, deg, rate, r, cnd, p, k, wc, wg, opts, a, c, g, &
       est)
    implicit none

! Parameters
    integer, value :: n, deg, p
    real(dp), intent(in) :: pt(3, 3, n), ps(3, 3), rate(n), r(n), cnd(n)
    complex(dp), value :: k
    logical, value :: wc, wg
    type(pm_opts), intent(in) :: opts
    complex(dp), intent(inout) :: a(:, :, :), c(:, :, :), g(:, :, :, :)
    real(dp), intent(out) :: est(n)

! Local variables
    complex(dp), dimension((p + 1)*(p + 2)/2, (p + 1)*(p + 2)/2, n) :: a0, c0, a1, c1
    complex(dp), dimension(3, (p + 1)*(p + 2)/2, (p + 1)*(p + 2)/2, n) :: g0, g1
    real(dp) :: qt(3, 3, n), ch(n), dmp(n), cr(n), e, u
    integer :: act(n), m, na, ng, nk, dmod, ds, dl, d0, d1, i, j
    logical :: guard, thin

    m = (p + 1)*(p + 2)/2
    est = -1.0_dp
    if (opts%fixed_order.gt.0) then
      call pm_far_tri(n, pt, ps, p, k, deg, .true., wc, wg, a, c, g)
      return
    end if
    dmod = pm_far_rule_degree(deg)
    if (opts%fixed_order.lt.0) then
      call pm_far_tri(n, pt, ps, p, k, dmod, .true., wc, wg, a, c, g)
      est = opts%tol
      return
    end if
    d1 = max(dmod, pm_far_rule_degree(2*p + 2))
    d0 = far_below(d1)
    ! Pairs below far_guard first: guard rung (rule below d0 to d0) runs alone, ends none;
    ! others join at d0.
    ng = count(r.lt.far_guard)
    na = 0
    nk = ng
    do i = 1, n
      if (r(i).lt.far_guard) then
        na = na + 1
        j = na
      else
        nk = nk + 1
        j = nk
      end if
      act(j) = i
      qt(:, :, j) = pt(:, :, i)
      dmp(i) = max(tri_diam(pt(:, :, i)), tri_diam(ps))
      cr(i) = credit_rate(r(i), rate(i))
    end do
    ch = 0
    dl = 0
    ds = d1
    na = n
    guard = ng.gt.0
    if (guard) then
      na = ng
      d1 = d0
      d0 = far_below(d0)
    end if
    call pm_far_tri(na, qt, ps, p, k, d0, .true., wc, wg, a0, c0, g0)
    do
      call pm_far_tri(na, qt, ps, p, k, d1, .true., wc, wg, a1, c1, g1)
      nk = 0
      do j = 1, na
        i = act(j)
        u = rel_change(a1(:, :, j), a0(:, :, j), c1(:, :, j), c0(:, :, j), m, .true., &
             wc, dmp(i))
        if (wg) u = max(u, sum(mag(g1(:, :, :, j) - g0(:, :, :, j)))/ &
             max(sum(mag(g1(:, :, :, j))), tiny(1.0_dp)))
        thin = cnd(i).ge.thin_cond
        e = far_est(u, ch(j), rung_credit(cr(i), d0, d1, thin .and. r(i).lt.far_guard), &
             cr(i), merge(d1 - dl, 0, .not.thin .and. r(i).ge.far_guard))
        if (.not.guard .and. (e.le.opts%tol .or. d1.ge.pm_far_maxdeg)) then
          est(i) = e
          a(1:m, 1:m, i) = a1(:, :, j)
          if (wc) c(1:m, 1:m, i) = c1(:, :, j)
          if (wg) g(:, 1:m, 1:m, i) = g1(:, :, :, j)
        else
          nk = nk + 1
          act(nk) = i
          ch(nk) = u
          qt(:, :, nk) = qt(:, :, j)
          a0(:, :, nk) = a1(:, :, j)
          if (wc) c0(:, :, nk) = c1(:, :, j)
          if (wg) g0(:, :, :, nk) = g1(:, :, :, j)
        end if
      end do
      if (guard) then
        if (ng.lt.n) call pm_far_tri(n - ng, qt(:, :, ng + 1:), ps, p, k, d1, .true., &
             wc, wg, a0(:, :, ng + 1:), c0(:, :, ng + 1:), g0(:, :, :, ng + 1:))
        guard = .false.
        nk = n
      end if
      if (nk.eq.0) exit
      na = nk
      dl = d0
      d0 = d1
      d1 = max(ds, pm_far_rule_degree(d1 + 2))       ! guard rung then ds
    end do

! Finished
    return
  end subroutine far_block


!=========================================================================================
! Max rule degree at least two below d1.

  pure integer function far_below(d1)
    implicit none

! Parameters
    integer, value :: d1

    far_below = d1 - 2
    do while (pm_far_rule_degree(far_below).gt.d1 - 2 .and. far_below.gt.1)
      far_below = far_below - 1
    end do

! Finished
    return
  end function far_below


!=========================================================================================
! Far-ladder credit rate at ratio r, model rate s: s; below far_guard,
! asinh(2 max(r, 1e-3)) (triangle side-on to an edge; s is for twice the distance), same
! cap.

  pure real(dp) function credit_rate(r, s)
    implicit none

! Parameters
    real(dp), value :: r, s

    credit_rate = s
    if (r.lt.far_guard) credit_rate = min(asinh(2*max(r, 1.0e-3_dp)), s)

! Finished
    return
  end function credit_rate


!=========================================================================================
! Credit e^(-far_credit rate (d1 - d0 - 1)) of far rung d0 to d1; none on rung to
! plateau_rule of thin pair.

  pure real(dp) function rung_credit(rate, d0, d1, thin)
    implicit none

! Parameters
    real(dp), value :: rate
    integer, value :: d0, d1
    logical, value :: thin

    rung_credit = 1
    if (.not.(thin .and. d1.eq.plateau_rule)) &
         rung_credit = exp(-far_credit*rate*(d1 - d0 - 1))

! Finished
    return
  end function rung_credit


!=========================================================================================
! Far-rung estimate, change u, credit w, after rung of change ch: ch with same credit, or
! (span > 0) over span degrees at rate; at least far_floor.

  pure real(dp) function far_est(u, ch, w, rate, span)
    implicit none

! Parameters
    real(dp), value :: u, ch, w, rate
    integer, value :: span

    if (span.gt.0 .and. ch.gt.0.0_dp) then
      far_est = max(u*w, ch*exp(-far_credit*rate*(span - 1)), far_floor)
    else
      far_est = max(max(u, ch)*w, far_floor)
    end if

! Finished
    return
  end function far_est


!=========================================================================================
! Far-ladder start, ratio r, rate, phase spread phi, model degree deg: least degree d
! from 2p + 2 whose lower rule d0 meets
! start_err (q^n + (phi/4)^n/n!) e^(-far_credit rate (d - d0 - 1)) <= tol,
! n = d0 + 1 - p, q = e^(-asinh(2 max(r, 1e-3))); else rule of max(deg, 2p + 2).

  pure integer function far_start(deg, p, r, rate, phi, tol) result(d)
    implicit none

! Parameters
    integer, value :: deg, p
    real(dp), value :: r, rate, phi, tol

! Local variables
    real(dp) :: w(3), q, qn, t, x
    integer :: dmod, d0, n, i, j

    dmod = pm_far_rule_degree(max(deg, 2*p + 2))
    x = 2*max(r, 1.0e-3_dp)
    q = 1/(x + sqrt(1 + x*x))
    w(1) = exp(-far_credit*rate)
    w(2) = w(1)*w(1)
    w(3) = w(2)*w(1)
    qn = 1
    t = 1
    n = 0
    i = 1
    j = 1
    do while (pm_far_degrees(i).lt.2*p + 2)
      i = i + 1
    end do
    ! Rules from 4: 2 to 4 degrees above lower rule.
    do
      d = pm_far_degrees(i)
      if (d.ge.dmod) return
      do while (pm_far_degrees(j + 1).le.d - 2)
        j = j + 1
      end do
      d0 = pm_far_degrees(j)
      do while (n.lt.d0 + 1 - p)
        n = n + 1
        qn = qn*q
        t = t*(0.25_dp*phi)/n
      end do
      if (start_err*(qn + t)*w(d - d0 - 1).le.tol) return
      i = i + 1
    end do

! Finished
    return
  end function far_start


!=========================================================================================
! Far-pair phase spread over |k|: max over T = pt, T' = ps of extent along centroid line
! plus (rho_T + rho_T')^2/(2 R0), at most triangle diameter; R0 centroid distance,
! rad = rho_T + rho_T'.

  pure real(dp) function phase_spread(pt, ps, rad)
    implicit none

! Parameters
    real(dp), intent(in) :: pt(3, 3), ps(3, 3)
    real(dp), value :: rad

! Local variables
    real(dp) :: u(3), a(3), b(3), r0, h

    u = (pt(:, 1) + pt(:, 2) + pt(:, 3) - ps(:, 1) - ps(:, 2) - ps(:, 3))/3
    r0 = norm2(u)
    a = matmul(u, pt)/r0
    b = matmul(u, ps)/r0
    h = rad*rad/(2*r0)
    phase_spread = max(min(tri_diam(pt), maxval(a) - minval(a) + h), &
         min(tri_diam(ps), maxval(b) - minval(b) + h))

! Finished
    return
  end function phase_spread


!=========================================================================================
! Initial ladder of B^(l)_ij = int_{edge l of T} N_i int_T' g N_j (T = pt, T' = ps):
! touch if an end equals a T' vertex (snap_pair); near if ratio < far_ratio or far rule
! > pm_far_maxdeg; else far (deg, rate from model; below far_guard: guard rung,
! credit_rate, thin from cond vs thin_cond; fixed order > pm_far_maxdeg: top rule).

  pure subroutine edge_start(pt, l, ps, p, k, cond, opts, lad)
    implicit none

! Parameters
    real(dp), intent(in) :: pt(3, 3), ps(3, 3)
    integer, value :: l, p
    complex(dp), value :: k
    real(dp), value :: cond
    type(pm_opts), intent(in) :: opts
    type(pm_edge_ladder), intent(out) :: lad

! Local variables
    real(dp) :: ea(3), eb(3), dm, r
    integer :: j

    lad%l = l
    lad%i = 0
    lad%chg = -1.0_dp
    lad%est = -1.0_dp
    lad%er = 0
    lad%rate = 0
    lad%deg = 0
    lad%d0 = 0
    lad%d1 = 0
    ea = pt(:, mod(l, 3) + 1)
    eb = pt(:, mod(l + 1, 3) + 1)
    lad%touch = .false.
    do j = 1, 3
      lad%touch = lad%touch .or. sum(abs(ea - ps(:, j))).le.0.0_dp .or. &
           sum(abs(eb - ps(:, j))).le.0.0_dp
    end do
    lad%near = .false.
    lad%guard = .false.
    lad%thin = .false.
    if (.not.lad%touch) then
      dm = max(tri_diam(pt), tri_diam(ps))
      r = seg_tri_dist(ea, eb, ps)/dm
      call pm_far_model(r, abs(k)*dm, pm_far_b(opts%tol), p, lad%deg, lad%rate)
      lad%rate = credit_rate(r, lad%rate)
      lad%guard = r.lt.far_guard
      lad%thin = lad%guard .and. cond.ge.thin_cond
      lad%deg = fixed_or(opts, lad%deg)
      lad%near = r.lt.opts%far_ratio .or. (lad%deg.gt.pm_far_maxdeg .and. &
           opts%fixed_order.le.0)
    end if

! Finished
    return
  end subroutine edge_start


!=========================================================================================
! Runs ladder lad of edge l of pt vs ps: first rung if none, at least more further rungs,
! then until change <= opts%tol or top (touch_max, pm_far_maxdeg); fixed order: one rung.
! Touching, near: touch_order sequence (near reports at least remainder and floor).  Far:
! rules two apart, credited change of last two rungs if guarded (guard rung first); b0
! moved per last credit.

  pure subroutine edge_run(pt, ps, p, k, opts, more, lad)
    implicit none

! Parameters
    real(dp), intent(in) :: pt(3, 3), ps(3, 3)
    integer, value :: p, more
    complex(dp), value :: k
    type(pm_opts), intent(in) :: opts
    type(pm_edge_ladder), intent(inout) :: lad

! Local variables
    real(dp) :: cr, u
    integer :: m, steps

    m = (p + 1)*(p + 2)/2
    steps = 0
    if (lad%touch .or. lad%near) then
      if (lad%i.eq.0) then
        call edge_eval(lad%near, pt, lad%l, ps, p, k, opts%tol, &
             fixed_or(opts, touch_order(opts%tol, 1)), lad%b, lad%er)
        lad%b0(1:m, 1:m) = lad%b(1:m, 1:m)
        lad%i = 1
      end if
      do while (opts%fixed_order.eq.0 .and. touch_order(opts%tol, lad%i).lt.touch_max &
           .and. (lad%i.eq.1 .or. steps.lt.more .or. lad%chg.gt.opts%tol))
        lad%b0(1:m, 1:m) = lad%b(1:m, 1:m)
        lad%i = lad%i + 1
        steps = steps + 1
        call edge_eval(lad%near, pt, lad%l, ps, p, k, opts%tol, &
             touch_order(opts%tol, lad%i), lad%b, lad%er)
        lad%chg = rel_change(lad%b, lad%b0, lad%b, lad%b0, m, .true., .false., 1.0_dp)
        lad%est = lad%chg
      end do
      if (opts%fixed_order.lt.0) lad%est = opts%tol
      if (lad%near .and. opts%fixed_order.le.0) then
        lad%est = max(lad%est, lad%er, pm_near_floor(pt, ps, p, k, opts%tol))
      end if
    else if (opts%fixed_order.ne.0) then
      if (lad%i.eq.0) call pm_far_edge(pt, lad%l, ps, p, k, lad%deg, lad%b)
      lad%b0(1:m, 1:m) = lad%b(1:m, 1:m)
      lad%i = 1
      if (opts%fixed_order.lt.0) lad%est = opts%tol
    else
      if (lad%i.eq.0) then
        lad%d1 = pm_far_rule_degree(lad%deg)
        lad%d0 = far_below(lad%d1)
        lad%chg = 0
        if (lad%guard) then
          call pm_far_edge(pt, lad%l, ps, p, k, far_below(lad%d0), lad%b0)
          call pm_far_edge(pt, lad%l, ps, p, k, lad%d0, lad%b)
          lad%chg = rel_change(lad%b, lad%b0, lad%b, lad%b0, m, .true., .false., 1.0_dp)
        else
          call pm_far_edge(pt, lad%l, ps, p, k, lad%d0, lad%b)
        end if
        lad%i = 1
      else if (lad%d1.lt.pm_far_maxdeg) then
        lad%d0 = lad%d1
        lad%d1 = pm_far_rule_degree(lad%d1 + 2)
      else
        return
      end if
      do
        lad%b0(1:m, 1:m) = lad%b(1:m, 1:m)
        call pm_far_edge(pt, lad%l, ps, p, k, lad%d1, lad%b)
        cr = rung_credit(lad%rate, lad%d0, lad%d1, lad%thin)
        u = rel_change(lad%b, lad%b0, lad%b, lad%b0, m, .true., .false., 1.0_dp)
        lad%est = max(merge(max(u, lad%chg), u, lad%guard)*cr, far_floor)
        lad%chg = u
        lad%i = lad%i + 1
        steps = steps + 1
        if ((lad%est.le.opts%tol .and. steps.ge.more) .or. lad%d1.ge.pm_far_maxdeg) exit
        lad%d0 = lad%d1
        lad%d1 = pm_far_rule_degree(lad%d1 + 2)
      end do
      lad%b0(1:m, 1:m) = lad%b(1:m, 1:m) + cr*(lad%b0(1:m, 1:m) - lad%b(1:m, 1:m))
    end if

! Finished
    return
  end subroutine edge_run


!=========================================================================================
! B of edge l of pt vs ps at base order n, near or touching rules.

  pure subroutine edge_eval(near, pt, l, ps, p, k, tol, n, b, er)
    implicit none

! Parameters
    logical, value :: near
    real(dp), intent(in) :: pt(3, 3)
    integer, value :: l
    real(dp), intent(in) :: ps(3, 3)
    integer, value :: p
    complex(dp), value :: k
    real(dp), value :: tol
    integer, value :: n
    complex(dp), intent(out) :: b(:, :)
    real(dp), intent(out) :: er

    er = 0
    if (near) then
      call pm_near_edge(pt, l, ps, p, k, tol, n, b, er)
    else
      call pm_touch_edge(pt, l, ps, p, k, n, b)
    end if

! Finished
    return
  end subroutine edge_eval


!=========================================================================================
! S_j = int_T' g N_j, S'_j = int_T' dg/dn' N_j, grad S_j (T' = ps0) at pts(:, i) over
! gauss_orders; est = max relative change of last two (-1 at positive fixed order).
! Unchanged result (same direct rule twice) verifies nothing: continue.

  pure subroutine pm_mom_point(ps0, p, k, pts, opts, s, sp, gs, est, status)
    implicit none

! Parameters
    real(dp), intent(in) :: ps0(3, 3), pts(:, :)
    integer, value :: p
    complex(dp), value :: k
    type(pm_opts), intent(in) :: opts
    complex(dp), intent(out) :: s(:, :), sp(:, :), gs(:, :, :)
    real(dp), intent(out) :: est
    integer, intent(out) :: status

! Local variables
    complex(dp) :: s0(pm_max_shapes), sp0(pm_max_shapes), gs0(3, pm_max_shapes)
    complex(dp) :: s1(pm_max_shapes), sp1(pm_max_shapes), gs1(3, pm_max_shapes)
    real(dp) :: o(3), ps(3, 3), x(3), e, dn, dm, cmag, cond
    integer :: ip, i, m, q
    logical :: ok

    est = -1.0_dp
    call pair_check(ps0, ps0, p, k, opts, dm, cond, status)
    if (status.ne.pm_status_ok) return
    status = pm_err_nonfinite_input
    if (.not.all(ieee_is_finite(pts))) return
    m = (p + 1)*(p + 2)/2
    o = ps0(:, 1)
    do i = 1, 3
      ps(:, i) = ps0(:, i) - o
    end do
    est = 0.0_dp
    do ip = 1, size(pts, 2)
      x = pts(:, ip) - o
      cmag = max(maxval(abs(ps0)), maxval(abs(pts(:, ip))))
      e = huge(1.0_dp)
      i = first_order(opts%tol)
      call pm_point_eval(x, ps, p, k, fixed_or(opts, gauss_orders(i)), cmag, s1, sp1, gs1)
      do while (opts%fixed_order.eq.0 .and. i.lt.size(gauss_orders))
        s0 = s1
        sp0 = sp1
        gs0 = gs1
        i = i + 1
        call pm_point_eval(x, ps, p, k, gauss_orders(i), cmag, s1, sp1, gs1)
        dn = sum(abs(s1(1:m))) + sum(abs(sp1(1:m))) + sum(abs(gs1(:, 1:m)))
        e = (sum(abs(s1(1:m) - s0(1:m))) + sum(abs(sp1(1:m) - sp0(1:m))) + &
             sum(abs(gs1(:, 1:m) - gs0(:, 1:m))))/max(dn, tiny(1.0_dp))
        if (.not.ieee_is_finite(e)) e = huge(1.0_dp)
        if (e.le.opts%tol .and. e.gt.0.0_dp) exit
      end do
      if (opts%fixed_order.eq.0) est = max(est, e)
      s(1:m, ip) = s1(1:m)
      sp(1:m, ip) = sp1(1:m)
      gs(:, 1:m, ip) = gs1(:, 1:m)
    end do
    if (opts%fixed_order.lt.0) est = opts%tol
    est = merge(-1.0_dp, max(est, cond_eps*cond), opts%fixed_order.gt.0)
    status = finish(est, opts%tol)
    ok = finite_block(s(1:m, 1:size(pts, 2))) .and. finite_block(sp(1:m, 1:size(pts, 2)))
    do q = 1, 3
      ok = ok .and. finite_block(gs(q, 1:m, 1:size(pts, 2)))
    end do
    if (.not.ok) status = pm_err_nonfinite_input

! Finished
    return
  end subroutine pm_mom_point


!=========================================================================================
! P_j(d) = int_T' N_j exp(ik d.y) (T' = ps), unit d = dirs(:, i), a-priori collapsed
! order; est = tol (-1 at positive fixed order).

  pure subroutine pm_mom_pw(ps, p, k, dirs, opts, pmom, est, status)
    implicit none

! Parameters
    real(dp), intent(in) :: ps(3, 3), dirs(:, :)
    integer, value :: p
    complex(dp), value :: k
    type(pm_opts), intent(in) :: opts
    complex(dp), intent(out) :: pmom(:, :)
    real(dp), intent(out) :: est
    integer, intent(out) :: status

! Local variables
    real(dp) :: dm, cond
    integer :: m

    est = -1.0_dp
    call pair_check(ps, ps, p, k, opts, dm, cond, status)
    if (status.ne.pm_status_ok) return
    status = pm_err_nonfinite_input
    if (.not.all(ieee_is_finite(dirs))) return
    status = pm_err_invalid_argument
    if (.not.all(abs(norm2(dirs, dim=1) - 1.0_dp).le.1.0e-9_dp)) return
    m = (p + 1)*(p + 2)/2
    call pm_pw_eval(ps, p, k, dirs, fixed_or(opts, pm_pw_order(abs(k)*dm, opts%tol)), &
         pmom)
    est = merge(-1.0_dp, max(opts%tol, cond_eps*cond), opts%fixed_order.gt.0)
    status = finish(est, opts%tol)
    if (.not.all(ieee_is_finite(abs(pmom(1:m, 1:size(dirs, 2)))))) &
         status = pm_err_nonfinite_input

! Finished
    return
  end subroutine pm_mom_pw

end module pm_moments
