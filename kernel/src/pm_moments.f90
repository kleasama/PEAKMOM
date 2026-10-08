! Moment matrices A, B, C, D of triangle pairs, point potentials and plane-wave moments
! with error control.  Touching pairs by regularized quadrature, near pairs by collapsed
! sinh rules over exact potentials, far pairs by symmetric triangle rules on both; pairs in
! contact without shared vertices are split into pieces that touch.

module pm_moments
! Constants
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use pm_kinds, only: dp, pm_status_ok, pm_err_invalid_argument, pm_err_nonfinite_input, &
       pm_err_degenerate_triangle, pm_err_tolerance_not_met, pm_err_overlapping
! Interfaces
  use pm_shapes, only: pm_max_shapes, pm_shape_nodes, pm_shape_eval
  use pm_geom, only: cross3, dist2, tri_check, tri_diam, tri_radius, tri_dist, &
       seg_tri_dist
  use pm_contact, only: pm_max_contacts, pm_max_pieces, pm_contact_points, pm_overlap, &
       pm_split, pm_overlap_pieces
  use pm_touch, only: pm_touch_tri, pm_touch_edge
  use pm_near, only: pm_near_tri, pm_near_edge, pm_near_floor
  use pm_far, only: pm_far_tri, pm_far_edge, pm_far_model, pm_far_b, pm_far_rule_degree, &
       pm_far_maxdeg
  use pm_point, only: pm_point_eval
  use pm_pw, only: pm_pw_eval, pm_pw_order

  implicit none

! Declare all entities private by default.
  private

! Declare the public entities.
  public :: pm_mom_a
  public :: pm_mom_b
  public :: pm_mom_c
  public :: pm_mom_d
  public :: pm_opts
  public :: pm_mom_pair
  public :: pm_far_class
  public :: pm_mom_far
  public :: pm_mom_point
  public :: pm_mom_pw
  public :: opts_ok

! Constant definitions
! Bits of parts: A_ij = int_T N_i int_T' g N_j, C_ij = int_T N_i int_T' dg/dn' N_j,
! B^(l)_ij = int_e_l N_i int_T' g N_j, D^(l)_ij = int_e'_l N_j int_T g N_i, with e_l and
! e'_l the edges l of T and T' from vertex l + 1 to l + 2 (arc length).
  integer, parameter :: pm_mom_a = 1
  integer, parameter :: pm_mom_b = 2
  integer, parameter :: pm_mom_c = 4
  integer, parameter :: pm_mom_d = 8

! Gauss orders of the point-potential sequence.
  integer, parameter :: gauss_orders(9) = [4, 6, 8, 10, 12, 16, 20, 24, 32]
! Touching and near pairs: the base order n1 = 4 + (log10(1/tol) - touch_c)/touch_slope of
! the calibrated model log10 err = -touch_c - touch_slope (n - 4), confirmed at n1 + 1 and
! escalated to n1 + 3, n1 + 7, n1 + 15 (at most touch_max) when the change misses tol.
  real(dp), parameter :: touch_c = 4.6_dp
  real(dp), parameter :: touch_slope = 1.15_dp
  integer, parameter :: touch_max = 32
! Far pairs: the change between two rules gap degrees apart, credited with
! e^(-far_credit rate (gap - 1)) of the model rate, estimates the finer rule, at least
! far_floor.
  real(dp), parameter :: far_credit = 0.75_dp
  real(dp), parameter :: far_floor = 3.0e-14_dp
! Distance ratio from which the bounding-sphere gap replaces the exact distance.
  real(dp), parameter :: far_sphere = 4.0_dp
! Rounding floor of the moments of a pair: machine epsilon times the conditioning d^2/2A
! of its thinner triangle, the relative error of an area or a normal computed from the
! vertices (a self pair of a cap of height 1e-6 d is off by 2e-11).
  real(dp), parameter :: cond_eps = 4.4e-16_dp

! Largest |k| diam accepted: the phase reductions work in default integers.
  real(dp), parameter :: max_kdiam = 1.0e8_dp

! Type definitions
! Relative tolerance, distance/diameter ratio from which a non-touching pair is far, the
! ratio of the diameter within which vertices of the two triangles are the same vertex,
! and a fixed quadrature order (0: adaptive orders with error estimates).
  type pm_opts
    real(dp) :: tol = 1.0e-8_dp
    real(dp) :: far_ratio = 0.25_dp
    real(dp) :: snap = 1.0e-10_dp
    integer :: fixed_order = 0
  end type pm_opts

contains

!=========================================================================================
! True when 0 < tol < 1, far_ratio is finite and positive, 0 < snap < 1 and
! -1 <= fixed_order <= 64: -1 takes the a-priori order of every path on trust, one
! evaluation and no estimate, as a positive fixed_order does for an order of its own.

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
! Each vertex of pt within eps of a not yet matched vertex of ps snapped onto it, the exact
! coincidences matched first (a vertex of pt within eps of two vertices of ps must take the
! one it equals, or two vertices of pt could end on one point); nshared counts the distinct
! shared vertices.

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
! Class of a pair of checked triangles with the larger diameter dm: pt, ps translated by
! -ps0(:, 1), nsh shared vertices, which only a bounding-sphere gap below far_sphere can
! have (snap_pair), and r the distance ratio of the pair over dm: the sphere gap from
! far_sphere on, the exact distance below it when no vertex is shared.  Without shared
! vertices deg and rate are the degree and rate of the far rule, and far tells whether
! that rule applies (r >= far_ratio, deg <= pm_far_maxdeg); else deg = 0.  An electrical
! size kabs dm above max_kdiam is the one input left to reject.  b is the tolerance term
! of the degree model (pm_far_b).

  pure subroutine pm_far_class(pt0, ps0, dm, p, kabs, b, opts, pt, ps, nsh, r, deg, &
       rate, far, status, tsum, ssum, trad, srad)
    implicit none

! Parameters
    real(dp), intent(in) :: pt0(3, 3), ps0(3, 3)
    real(dp), value :: dm, kabs, b
    integer, value :: p
    type(pm_opts), intent(in) :: opts
    real(dp), intent(out) :: pt(3, 3), ps(3, 3), r, rate
    integer, intent(out) :: nsh, deg, status
    logical, intent(out) :: far
    real(dp), intent(in) :: tsum(3), ssum(3), trad, srad

! Local variables
    real(dp) :: o(3), kd
    integer :: i

    far = .false.
    deg = 0
    rate = 0
    r = 0
    nsh = 0
    kd = kabs*dm
    status = pm_err_invalid_argument
    if (kd.gt.max_kdiam) return
    status = pm_status_ok
    o = ps0(:, 1)
    do i = 1, 3
      pt(:, i) = pt0(:, i) - o
      ps(:, i) = ps0(:, i) - o
    end do
    r = (sqrt(dist2(tsum, ssum))/3 - trad - srad)/dm
    if (r.lt.far_sphere) then
      call snap_pair(pt, ps, opts%snap*dm, nsh)
      ! A triangle whose vertices are not distinct at the snapping distance has collapsed.
      if (min(dist2(pt(:, 1), pt(:, 2)), dist2(pt(:, 2), pt(:, 3)), &
           dist2(pt(:, 3), pt(:, 1))).le.0.0_dp) status = pm_err_degenerate_triangle
      if (nsh.gt.0 .or. status.ne.pm_status_ok) return
      r = tri_dist(pt, ps)/dm
    end if
    call pm_far_model(r, kd, b, p, deg, rate)
    deg = fixed_or(opts, deg)
    far = r.ge.opts%far_ratio .and. deg.le.pm_far_maxdeg

! Finished
    return
  end subroutine pm_far_class


!=========================================================================================
! The far moments A and, with wg, G (m, m, n and 3, m, m, n) of the n pairs pt(:, :, i),
! ps that pm_far_class found far with the same deg, their estimates (at least the floor
! of their conditionings cnd) and statuses as from pm_mom_pair.

  pure subroutine pm_mom_far(n, pt, ps, p, k, deg, rate, cnd, wg, opts, a, g, est, status)
    implicit none

! Parameters
    integer, value :: n, p, deg
    real(dp), intent(in) :: pt(3, 3, n), ps(3, 3), rate(n), cnd(n)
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
    call far_block(n, pt, ps, deg, rate, p, k, .false., wg, opts, a, c, g, est)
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
! Parts of T = pt0, T' = ps0 at order p, est the largest estimate, at least the rounding
! floor cond_eps cond; at a fixed order est is -1 unless a near block, always adaptive,
! reports its own.  With g present, a far pair wanting B, C or D returns
! G_ij = int_T N_i int_T' grad g N_j in place of B, C and D, and with_g = .true.  With bq
! and dq present they receive the B and D of the rung before the last of their ladders
! (the blocks themselves where no ladder ran), for the estimate of a composed block.

  pure recursive subroutine pm_mom_pair(pt0, ps0, p, k, parts, opts, a, b, c, d, est, &
       status, g, with_g, bq, dq)
    implicit none

! Parameters
    real(dp), intent(in) :: pt0(3, 3), ps0(3, 3)
    integer, value :: p, parts
    complex(dp), value :: k
    type(pm_opts), intent(in) :: opts
    complex(dp), intent(inout) :: a(:, :), b(:, :, :), c(:, :), d(:, :, :)
    real(dp), intent(out) :: est
    integer, intent(out) :: status
    complex(dp), intent(inout), optional :: g(:, :, :), bq(:, :, :), dq(:, :, :)
    logical, intent(out), optional :: with_g

! Local variables
    complex(dp) :: w(pm_max_shapes, pm_max_shapes), w0(pm_max_shapes, pm_max_shapes)
    complex(dp), dimension(pm_max_shapes, pm_max_shapes, 1) :: a1, c1
    complex(dp) :: g1(3, pm_max_shapes, pm_max_shapes, 1)
    real(dp) :: pt(3, 3, 1), ps(3, 3), cp(3, pm_max_contacts), e, e1(1), dm, r, rate, ka
    real(dp) :: bm, ct0(3), cs0(3), cond
    integer :: l, m, nsh, deg, nc
    logical :: wa, wc, far, wg, ok

    est = -1.0_dp
    if (present(with_g)) with_g = .false.
    call pair_check(pt0, ps0, p, k, opts, dm, cond, status)
    if (status.ne.pm_status_ok) return
    ka = abs(k)
    bm = pm_far_b(opts%tol)
    do l = 1, 3
      ct0(l) = pt0(l, 1) + pt0(l, 2) + pt0(l, 3)
      cs0(l) = ps0(l, 1) + ps0(l, 2) + ps0(l, 3)
    end do
    call pm_far_class(pt0, ps0, dm, p, ka, bm, opts, pt(:, :, 1), ps, nsh, r, deg, rate, &
         far, status, ct0, cs0, tri_radius(pt0), tri_radius(ps0))
    if (status.ne.pm_status_ok) return
    if (parts.lt.1 .or. parts.gt.15) then
      status = pm_err_invalid_argument
      return
    end if
    m = (p + 1)*(p + 2)/2

    ! In contact beyond the shared vertices: overlapping, or split into touching pieces.
    if (nsh.lt.3 .and. (nsh.gt.0 .or. r.le.opts%snap)) then
      ok = pm_overlap(pt(:, :, 1), ps, opts%snap)
      if (ok) then
        call overlap_pair(pt(:, :, 1), ps, p, k, parts, opts, a, b, c, d, est, status)
      else
        call pm_contact_points(pt(:, :, 1), ps, opts%snap*dm, nc, cp)
        if (nc.ne.0) call contact_pair(pt(:, :, 1), ps, p, k, parts, nc, cp, opts, a, &
             b, c, d, est, status, ok)
      end if
      if (ok) then
        if (present(bq)) bq(1:m, 1:m, :) = b(1:m, 1:m, :)
        if (present(dq)) dq(1:m, 1:m, :) = d(1:m, 1:m, :)
        if ((status.eq.pm_status_ok .or. status.eq.pm_err_tolerance_not_met) .and. &
             est.ge.0.0_dp) then
          est = max(est, cond_eps*cond)
          status = finish(est, opts%tol)
        end if
        return
      end if
    end if
    wa = iand(parts, pm_mom_a).ne.0
    wc = iand(parts, pm_mom_c).ne.0
    wg = present(g) .and. far .and. iand(parts, pm_mom_b + pm_mom_c + pm_mom_d).ne.0
    if (present(with_g)) with_g = wg

    est = merge(-1.0_dp, 0.0_dp, opts%fixed_order.gt.0)
    if (far .and. (wg .or. wa .or. wc)) then
      call far_block(1, pt, ps, deg, [rate], p, k, wc .and. .not.wg, wg, opts, a1, c1, &
           g1, e1)
      est = e1(1)
      a(1:m, 1:m) = a1(1:m, 1:m, 1)
      if (wc .and. .not.wg) c(1:m, 1:m) = c1(1:m, 1:m, 1)
      if (wg) g(:, 1:m, 1:m) = g1(:, 1:m, 1:m, 1)
    else if (wa .or. wc) then
      call pair_block(nsh.eq.0, pt(:, :, 1), ps, p, k, wa, wc, opts, a, c, est)
    end if
    do l = 1, 3
      if (iand(parts, pm_mom_b).ne.0 .and. .not.wg) then
        call edge_block(pt(:, :, 1), l, ps, p, k, opts, w, w0, e)
        b(1:m, 1:m, l) = w(1:m, 1:m)
        if (present(bq)) bq(1:m, 1:m, l) = w0(1:m, 1:m)
        est = max(est, e)
      end if
      if (iand(parts, pm_mom_d).ne.0 .and. .not.wg) then
        call edge_block(ps, l, pt(:, :, 1), p, k, opts, w, w0, e)
        d(1:m, 1:m, l) = transpose(w(1:m, 1:m))
        if (present(dq)) dq(1:m, 1:m, l) = transpose(w0(1:m, 1:m))
        est = max(est, e)
      end if
    end do
    if (est.ge.0.0_dp) est = max(est, cond_eps*cond)
    status = finish(est, opts%tol)

    ! Values that overflowed (a lossy k far from the pair) are an error, not a result.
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
  end subroutine pm_mom_pair


!=========================================================================================
! Status of the inputs: order 1 <= p <= 3, valid options, finite k, triangles pt, ps and
! |k| dm <= max_kdiam, dm the larger diameter and cond the larger conditioning.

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
! True when every entry of z is finite.

  pure logical function finite_block(z)
    implicit none

! Parameters
    complex(dp), intent(in) :: z(:, :)

    finite_block = all(ieee_is_finite(real(z))) .and. all(ieee_is_finite(aimag(z)))

! Finished
    return
  end function finite_block


!=========================================================================================
! Moments of a pair in contact at the nc points cp beyond its shared vertices: both
! triangles are split at the points into pieces sharing them (pieces_pair does the rest).
! More points than pm_max_contacts (nc < 0) are reported as overlapping; done is false
! when no point split either triangle.

  pure recursive subroutine contact_pair(pt, ps, p, k, parts, nc, cp, opts, a, b, c, d, &
       est, status, done)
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

! Local variables
    real(dp), dimension(3, 3 + pm_max_contacts) :: xt, xs, lt, ls
    integer :: st(3, pm_max_pieces), ss(3, pm_max_pieces), nt, ns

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
         status)

! Finished
    return
  end subroutine contact_pair


!=========================================================================================
! Moments of coplanar triangles with overlapping interiors through the pieces of their
! arrangement (pm_overlap_pieces), C = 0 as for any coplanar pair; pm_err_overlapping
! when the overlap is degenerate.

  pure recursive subroutine overlap_pair(pt, ps, p, k, parts, opts, a, b, c, d, est, &
       status)
    implicit none

! Parameters
    real(dp), intent(in) :: pt(3, 3), ps(3, 3)
    integer, value :: p, parts
    complex(dp), value :: k
    type(pm_opts), intent(in) :: opts
    complex(dp), intent(inout) :: a(:, :), b(:, :, :), c(:, :), d(:, :, :)
    real(dp), intent(out) :: est
    integer, intent(out) :: status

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
         opts, a, b, c, d, est, status)

! Finished
    return
  end subroutine overlap_pair


!=========================================================================================
! Moments of a pair from its pieces (vertex index triples st, ss into the point lists xt,
! xs with barycentrics lt, ls in the parents): the moments of every pair of pieces mapped
! through the parent shapes (N_i = sum_k N_i(node k) N'_k on a piece) and summed, B and D
! from the sub-edges on the parent edges; est is the sum of the absolute changes of the
! pieces over the size of the sum (a family below 1e-3 of all judged at that scale), the
! largest over the families A, B, C, D.  A piece pair without a result (change above 1,
! or not finite) is left out, its reach |T_a| |T_b|/d at the distance d, at least the
! larger diameter (or an edge length for |T_a|; a bound with margin), counted as its change.

  pure recursive subroutine pieces_pair(p, k, parts, nt, st, lt, xt, ns, ss, ls, xs, &
       opts, a, b, c, d, est, status)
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

! Local variables
    real(dp) :: mt(pm_max_shapes, pm_max_shapes, pm_max_pieces)
    real(dp) :: ms(pm_max_shapes, pm_max_shapes, pm_max_pieces)
    real(dp) :: ta(3, 3), tb(3, 3), qa(3, 3), qb(3, 3), e, ea(4), sz(4), dist, ab(2)
    complex(dp), dimension(pm_max_shapes, pm_max_shapes) :: wa, wc, w
    complex(dp), dimension(pm_max_shapes, pm_max_shapes, 3) :: wb, wd
    integer :: ia, ib, l, ll, m, nsh, sub

    m = (p + 1)*(p + 2)/2
    call shape_matrix(p, m, nt, st, lt, mt)
    call shape_matrix(p, m, ns, ss, ls, ms)
    sub = iand(parts, pm_mom_a + pm_mom_c)
    if (iand(parts, pm_mom_a).ne.0) a(1:m, 1:m) = 0
    if (iand(parts, pm_mom_b).ne.0) b(1:m, 1:m, :) = 0
    if (iand(parts, pm_mom_c).ne.0) c(1:m, 1:m) = 0
    if (iand(parts, pm_mom_d).ne.0) d(1:m, 1:m, :) = 0
    ea = 0
    status = pm_status_ok
    do ia = 1, nt
      ta = xt(:, st(:, ia))
      ab(1) = 0.5_dp*norm2(cross3(ta(:, 2) - ta(:, 1), ta(:, 3) - ta(:, 1)))
      do ib = 1, ns
        tb = xs(:, ss(:, ib))
        ab(2) = 0.5_dp*norm2(cross3(tb(:, 2) - tb(:, 1), tb(:, 3) - tb(:, 1)))
        dist = max(tri_dist(ta, tb), tri_diam(ta), tri_diam(tb))
        if (sub.ne.0) then
          call pm_mom_pair(ta, tb, p, k, sub, opts, wa, wb, wc, wd, e, status)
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
        ! Edge ll of a piece lies on the parent edge l when both its ends have lam(l) = 0.
        do ll = 1, 3
          if (iand(parts, pm_mom_b).ne.0) then
            l = parent_edge(lt(:, st(mod(ll, 3) + 1, ia)), &
                 lt(:, st(mod(ll + 1, 3) + 1, ia)))
            if (l.gt.0) then
              call edge_block(qa, ll, qb, p, k, opts, w, wc, e)
              if (.not.finite_block(w(1:m, 1:m))) e = 2
              if (e.gt.1) then
                ea(2) = ea(2) + ab(2)/dist* &
                     norm2(qa(:, mod(ll, 3) + 1) - qa(:, mod(ll + 1, 3) + 1))
              else
                ea(2) = ea(2) + e*sum(abs(w(1:m, 1:m)))
                call add_mapped(m, mt(:, :, ia), w, ms(:, :, ib), b(:, :, l))
              end if
            end if
          end if
          if (iand(parts, pm_mom_d).ne.0) then
            l = parent_edge(ls(:, ss(mod(ll, 3) + 1, ib)), &
                 ls(:, ss(mod(ll + 1, 3) + 1, ib)))
            if (l.gt.0) then
              call edge_block(qb, ll, qa, p, k, opts, w, wc, e)
              if (.not.finite_block(w(1:m, 1:m))) e = 2
              if (e.gt.1) then
                ea(4) = ea(4) + ab(1)/dist* &
                     norm2(qb(:, mod(ll, 3) + 1) - qb(:, mod(ll + 1, 3) + 1))
              else
                ea(4) = ea(4) + e*sum(abs(w(1:m, 1:m)))
                w(1:m, 1:m) = transpose(w(1:m, 1:m))
                call add_mapped(m, mt(:, :, ia), w, ms(:, :, ib), d(:, :, l))
              end if
            end if
          end if
        end do
      end do
    end do
    est = -1.0_dp
    if (opts%fixed_order.eq.0) then
      ! Only the wanted families: the others were never written; C, null for a coplanar
      ! pair, at least at the pair scale.
      sz = tiny(1.0_dp)
      if (iand(parts, pm_mom_a).ne.0) sz(1) = sum(mag(a(1:m, 1:m)))
      if (iand(parts, pm_mom_b).ne.0) sz(2) = sum(mag(b(1:m, 1:m, :)))
      if (iand(parts, pm_mom_c).ne.0) sz(3) = max(sum(mag(c(1:m, 1:m))), &
           1.0e-3_dp*sz(1)/max(tri_diam(xt(:, 1:3)), tri_diam(xs(:, 1:3))))
      if (iand(parts, pm_mom_d).ne.0) sz(4) = sum(mag(d(1:m, 1:m, :)))
      est = maxval(ea/sz, mask=[(iand(parts, 2**l).ne.0, l = 0, 3)])
    end if
    status = finish(est, opts%tol)
    do l = 1, 3
      if (iand(parts, pm_mom_b).ne.0) then
        if (.not.finite_block(b(1:m, 1:m, l))) status = pm_err_nonfinite_input
      end if
      if (iand(parts, pm_mom_d).ne.0) then
        if (.not.finite_block(d(1:m, 1:m, l))) status = pm_err_nonfinite_input
      end if
    end do

! Finished
    return
  end subroutine pieces_pair


!=========================================================================================
! mat(i, j, ia) = N_i at node j of piece ia, the parent shapes at the nodes of the pieces
! sub with vertex barycentrics lam.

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
! z = z + mt w ms^T over the first m shapes.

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
! The parent edge l (opposite vertex l) holding both points of barycentrics l1, l2, else 0.

  pure integer function parent_edge(l1, l2)
    implicit none

! Parameters
    real(dp), intent(in) :: l1(3), l2(3)

    parent_edge = findloc(l1.le.0 .and. l2.le.0, .true., 1)

! Finished
    return
  end function parent_edge


!=========================================================================================
! pm_status_ok when est <= tol, else pm_err_tolerance_not_met.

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
! opts%fixed_order when positive, else n.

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
! Starting index into gauss_orders: 1 plus the number of 1e-4, 1e-6, ..., 1e-12 above tol.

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
! Order i of the touching sequence for tol: the model order n1 for i = 1, then
! n1 + 2**(i-1) - 1, at most touch_max.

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
! |z| as sqrt(re^2 + im^2): within an ulp of the library's hypot, without the call.

  elemental real(dp) function mag(z)
    implicit none

! Parameters
    complex(dp), intent(in) :: z

    mag = sqrt(real(z, dp)**2 + aimag(z)**2)

! Finished
    return
  end function mag


!=========================================================================================
! Largest relative change of the wanted families on the leading m x m block: x (A) at
! its own scale sum|x1|, y (C, null for a coplanar pair) at least at the pair scale
! 1e-3 sum|x1|/dm, dm the diameter (C carries one power of length less than A); huge when
! the change is not finite.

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
! A and C (wa, wc) of a near (pm_near_tri) or touching (pm_touch_tri) pair at the
! touch_order sequence until the relative change est <= tol (est = -1 at a fixed order);
! A, always integrated, is always judged; a near pair reports at least the floor of its
! potentials.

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
    if (near .and. opts%fixed_order.eq.0) then
      est = max(est, er, pm_near_floor(pt, ps, p, k, opts%tol))
    end if
    if (wa) a(1:m, 1:m) = a1(1:m, 1:m)
    if (wc) c(1:m, 1:m) = c1(1:m, 1:m)

! Finished
    return
  end subroutine pair_block


!=========================================================================================
! A and C of the pair at the base order n by the near or the touching rules.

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
! A, C (wc) and G (wg) of the n far pairs pt(:, :, i), ps with the model degree deg and
! the rates rate(i): a, c (m, m, n), g (3, m, m, n).  The ladder starts at the rule of
! deg (at least the rule of degree 2p + 2) against the rule two degrees below it and goes
! two degrees up at a time; a pair leaves it when its credited change est is within tol
! or the degree reaches pm_far_maxdeg; est is -1 at a fixed order.  The change of the
! last two steps is taken, so that two rules that happen to agree cannot end the ladder.
! A is always integrated and judged, G as one family.

  pure subroutine far_block(n, pt, ps, deg, rate, p, k, wc, wg, opts, a, c, g, est)
    implicit none

! Parameters
    integer, value :: n, deg, p
    real(dp), intent(in) :: pt(3, 3, n), ps(3, 3), rate(n)
    complex(dp), value :: k
    logical, value :: wc, wg
    type(pm_opts), intent(in) :: opts
    complex(dp), intent(inout) :: a(:, :, :), c(:, :, :), g(:, :, :, :)
    real(dp), intent(out) :: est(n)

! Local variables
    complex(dp), dimension((p + 1)*(p + 2)/2, (p + 1)*(p + 2)/2, n) :: a0, c0, a1, c1
    complex(dp), dimension(3, (p + 1)*(p + 2)/2, (p + 1)*(p + 2)/2, n) :: g0, g1
    real(dp) :: qt(3, 3, n), ch(n), dmp(n), e, u
    integer :: act(n), m, na, nk, dmod, d0, d1, i, j

    m = (p + 1)*(p + 2)/2
    est = -1.0_dp
    if (opts%fixed_order.gt.0) then
      call pm_far_tri(n, pt, ps, p, k, deg, .true., wc, wg, a, c, g)
      return
    end if
    dmod = pm_far_rule_degree(deg)
    if (opts%fixed_order.lt.0) then
      call pm_far_tri(n, pt, ps, p, k, dmod, .true., wc, wg, a, c, g)
      return
    end if
    d1 = max(dmod, pm_far_rule_degree(2*p + 2))
    d0 = far_below(d1)
    na = n
    do i = 1, n
      act(i) = i
      dmp(i) = max(tri_diam(pt(:, :, i)), tri_diam(ps))
    end do
    qt = pt
    ch = 0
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
        e = max(max(u, ch(j))*exp(-far_credit*rate(i)*(d1 - d0 - 1)), far_floor)
        if (e.le.opts%tol .or. d1.ge.pm_far_maxdeg) then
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
      if (nk.eq.0) exit
      na = nk
      d0 = d1
      d1 = pm_far_rule_degree(d1 + 2)
    end do

! Finished
    return
  end subroutine far_block


!=========================================================================================
! Largest rule degree at least two below the rule degree d1.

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
! B^(l)_ij = int_{edge l of T} N_i int_T' g N_j (T = pt, T' = ps) with estimate est and
! the block b0 whose difference from b is the estimated error (the rung before of a
! touching or near ladder, the credited rule below of a far one, b itself without a
! ladder): edges touching T' by pm_touch_edge and near edges by pm_near_edge at the
! touch_order sequence, other edges as far.

  pure subroutine edge_block(pt, l, ps, p, k, opts, b, b0, est)
    implicit none

! Parameters
    real(dp), intent(in) :: pt(3, 3), ps(3, 3)
    integer, value :: l, p
    complex(dp), value :: k
    type(pm_opts), intent(in) :: opts
    complex(dp), intent(out) :: b(:, :), b0(:, :)
    real(dp), intent(out) :: est

! Local variables
    real(dp) :: ea(3), eb(3), dm, r, rate, er
    integer :: i, j, m, deg, d0, d1
    logical :: touch, near

    m = (p + 1)*(p + 2)/2

    ! The edge touches T' when an end point equals a vertex of T' (snapped by snap_pair).
    ea = pt(:, mod(l, 3) + 1)
    eb = pt(:, mod(l + 1, 3) + 1)
    touch = .false.
    do j = 1, 3
      touch = touch .or. sum(abs(ea - ps(:, j))).le.0.0_dp .or. &
           sum(abs(eb - ps(:, j))).le.0.0_dp
    end do
    est = -1.0_dp
    near = .false.
    dm = max(tri_diam(pt), tri_diam(ps))
    if (.not.touch) then
      r = seg_tri_dist(ea, eb, ps)/dm
      call pm_far_model(r, abs(k)*dm, pm_far_b(opts%tol), p, deg, rate)
      deg = fixed_or(opts, deg)
      near = r.lt.opts%far_ratio .or. deg.gt.pm_far_maxdeg
    end if
    if (touch .or. near) then
      i = 1
      call edge_eval(near, pt, l, ps, p, k, opts%tol, fixed_or(opts, &
           touch_order(opts%tol, 1)), b, er)
      b0(1:m, 1:m) = b(1:m, 1:m)
      do while (opts%fixed_order.eq.0 .and. touch_order(opts%tol, i).lt.touch_max)
        b0(1:m, 1:m) = b(1:m, 1:m)
        i = i + 1
        call edge_eval(near, pt, l, ps, p, k, opts%tol, touch_order(opts%tol, i), b, er)
        est = rel_change(b, b0, b, b0, m, .true., .false., 1.0_dp)
        if (est.le.opts%tol) exit
      end do
      if (near .and. opts%fixed_order.eq.0) then
        est = max(est, er, pm_near_floor(pt, ps, p, k, opts%tol))
      end if
    else if (opts%fixed_order.ne.0) then
      call pm_far_edge(pt, l, ps, p, k, deg, b)
      b0(1:m, 1:m) = b(1:m, 1:m)
    else
      d1 = pm_far_rule_degree(deg)
      d0 = far_below(d1)
      call pm_far_edge(pt, l, ps, p, k, d0, b)
      do
        b0(1:m, 1:m) = b(1:m, 1:m)
        call pm_far_edge(pt, l, ps, p, k, d1, b)
        er = exp(-far_credit*rate*(d1 - d0 - 1))
        est = max(rel_change(b, b0, b, b0, m, .true., .false., 1.0_dp)*er, far_floor)
        if (est.le.opts%tol .or. d1.ge.pm_far_maxdeg) exit
        d0 = d1
        d1 = pm_far_rule_degree(d1 + 2)
      end do
      ! The credited change is the estimate, so b0 is moved to where the credit puts it.
      b0(1:m, 1:m) = b(1:m, 1:m) + er*(b0(1:m, 1:m) - b(1:m, 1:m))
    end if

! Finished
    return
  end subroutine edge_block


!=========================================================================================
! B of edge l of pt against ps at the base order n by the near or the touching rules.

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
! S_j = int_T' g N_j, S'_j = int_T' dg/dn' N_j and grad S_j (T' = ps0) at the points
! pts(:, i) over successive gauss_orders, est the largest relative change of the last two
! orders (-1 at a fixed order).  An unchanged result (the same direct rule twice) verifies
! nothing, so the orders go on.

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
    est = merge(-1.0_dp, max(est, cond_eps*cond), opts%fixed_order.ne.0)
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
! P_j(d) = int_T' N_j exp(ik d.y) (T' = ps) for the unit directions d = dirs(:, i) at the
! a-priori collapsed Gauss order; est = tol (-1 at a fixed order).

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
    est = merge(-1.0_dp, max(opts%tol, cond_eps*cond), opts%fixed_order.ne.0)
    status = finish(est, opts%tol)
    if (.not.all(ieee_is_finite(abs(pmom(1:m, 1:size(dirs, 2)))))) &
         status = pm_err_nonfinite_input

! Finished
    return
  end subroutine pm_mom_pw

end module pm_moments
