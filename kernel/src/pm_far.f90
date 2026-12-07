! Far-pair moments A, C (triangle x triangle), B (edge x triangle): symmetric triangle
! rules, a-priori degree model, libm-free exp(ikr) over strips.

module pm_far
! Constants
  use, intrinsic :: iso_c_binding, only: c_intptr_t, c_loc
  use, intrinsic :: iso_fortran_env, only: int64
  use pm_kinds, only: dp, pi4
! Interfaces
  use pm_shapes, only: pm_max_shapes, pm_shape_nodes
  use pm_quadrature, only: pm_tri_table_max_degree, pm_tri_table_max_points, &
       pm_tri_dunavant, pm_tri_dunavant_degree, pm_tri_orbit_max_degree, &
       pm_tri_orbit_max_points, pm_tri_orbits, pm_tri_orbits_degree, pm_gauss_1d
  use pm_geom, only: cross3

  implicit none

! Private by default.
  private

! Public entities.
  public :: pm_far_tri
  public :: pm_far_edge
  public :: pm_far_rule_degree
  public :: pm_far_tables
  public :: pm_eik

! Constant definitions
! Max Gauss points per edge direction, max rule degree, max triangle-rule points,
! observation points per exp(ikR) strip.
  integer, parameter :: max_gauss = 21
  integer, parameter :: pm_far_maxdeg = pm_tri_orbit_max_degree
  integer, parameter :: max_points = pm_tri_orbit_max_points
  integer, parameter :: strip_len = 32
! Max observation points of pairs done together (>= max_points).
  integer, parameter :: max_obs = 512
! Dunavant rules with weighted shapes per order; filled once by pm_far_tables.
  integer, parameter :: table_rules = 12
  integer, parameter :: table_degrees(table_rules) = [1, 2, 4, 5, 6, 8, 9, 10, 12, 13, &
       14, 17]
  logical, save :: table_ready = .false.
  integer, save :: table_nq(table_rules)
  real(dp), save :: table_bq(3, pm_tri_table_max_points, table_rules)
  real(dp), save :: table_wq(pm_tri_table_max_points, table_rules)
  real(dp), save :: table_nw(pm_max_shapes, pm_tri_table_max_points, 3, table_rules)

contains

!=========================================================================================
! A_ij = int_T N_i int_T' g N_j, C_ij = int_T N_i int_T' dg/dn' N_j, with want_g
! G_ij = int_T N_i int_T' grad g N_j; n pairs T = pt(:, :, i), T' = ps, one frame,
! degree-deg rule on both; a, c (m, m, n), g (3, m, m, n).  grad g = (x - y) F,
! dg/dn' = (y - x).n' F, F = (ikR - 1) exp(ikR)/(4 pi R^3).  Pairs share source points
! and strips; values independent of company.  Core per order (far_core3, 6, 10).  Strips
! start 32-byte aligned in w: 16-byte stack (Win64) would split vector accesses over
! cache lines.

  pure subroutine pm_far_tri(n, pt, ps, p, k, deg, want_a, want_c, want_g, a, c, g)
    implicit none

! Parameters
    integer, value :: n, p, deg
    real(dp), intent(in) :: pt(3, 3, n), ps(3, 3)
    complex(dp), value :: k
    logical, value :: want_a, want_c, want_g
    complex(dp), intent(inout), contiguous :: a(:, :, :), c(:, :, :), g(:, :, :, :)

! Local variables
    real(dp), target :: w(strip_len*(5 + 10*((p + 1)*(p + 2)/2)) + 3)
    integer :: o(8)

    o(1) = 1 + int(iand(ishft(-transfer(c_loc(w), 0_c_intptr_t), -3), 3_c_intptr_t))
    o(2:6) = o(1) + strip_len*[1, 2, 3, 4, 5]
    o(7:8) = o(6) + strip_len*((p + 1)*(p + 2))*[1, 2]
    select case (p)
    case (1)
      call far_core3(n, pt, ps, p, k, deg, want_a, want_c, want_g, a, c, g, w(o(1)), &
           w(o(2)), w(o(3)), w(o(4)), w(o(5)), w(o(6)), w(o(7)), w(o(8)))
    case (2)
      call far_core6(n, pt, ps, p, k, deg, want_a, want_c, want_g, a, c, g, w(o(1)), &
           w(o(2)), w(o(3)), w(o(4)), w(o(5)), w(o(6)), w(o(7)), w(o(8)))
    case default
      call far_core10(n, pt, ps, p, k, deg, want_a, want_c, want_g, a, c, g, w(o(1)), &
           w(o(2)), w(o(3)), w(o(4)), w(o(5)), w(o(6)), w(o(7)), w(o(8)))
    end select

! Finished
    return
  end subroutine pm_far_tri


!=========================================================================================
! pm_far_tri, order 1 (3 shapes); strip workspaces r, er, ei, gr, gi, ha, hc, hy.

  pure subroutine far_core3(n, pt, ps, p, k, deg, want_a, want_c, want_g, a, c, g, r, &
       er, ei, gr, gi, ha, hc, hy)
    implicit none

! Constant definitions
    integer, parameter :: m = 3

    include 'pm_far_core.inc'
  end subroutine far_core3


!=========================================================================================
! pm_far_tri, order 2 (6 shapes); strip workspaces r, er, ei, gr, gi, ha, hc, hy.

  pure subroutine far_core6(n, pt, ps, p, k, deg, want_a, want_c, want_g, a, c, g, r, &
       er, ei, gr, gi, ha, hc, hy)
    implicit none

! Constant definitions
    integer, parameter :: m = 6

    include 'pm_far_core.inc'
  end subroutine far_core6


!=========================================================================================
! pm_far_tri, order 3 (10 shapes); strip workspaces r, er, ei, gr, gi, ha, hc, hy.

  pure subroutine far_core10(n, pt, ps, p, k, deg, want_a, want_c, want_g, a, c, g, r, &
       er, ei, gr, gi, ha, hc, hy)
    implicit none

! Constant definitions
    integer, parameter :: m = 10

    include 'pm_far_core.inc'
  end subroutine far_core10


!=========================================================================================
! B_ij = int_{edge l of T} N_i int_T' g N_j (arc length; T = pt, T' = ps; edge l from
! vertex l + 1 to l + 2): degree-deg rule on T', min((deg + 2)/2, max_gauss) Gauss
! points on the edge.

  pure subroutine pm_far_edge(pt, l, ps, p, k, deg, b)
    implicit none

! Parameters
    real(dp), intent(in) :: pt(3, 3), ps(3, 3)
    integer, value :: l, p, deg
    complex(dp), value :: k
    complex(dp), intent(inout) :: b(:, :)

! Local variables
    real(dp) :: bq(3, max_points), wq(max_points), nw(pm_max_shapes, max_points)
    real(dp) :: y(max_points, 3)
    real(dp) :: tg(max_gauss), wg(max_gauss), be(3, max_gauss)
    real(dp) :: ne(pm_max_shapes, max_gauss), h(max_gauss, pm_max_shapes, 2)
    real(dp) :: x(max_gauss, 3), r(max_gauss), er(max_gauss), ei(max_gauss)
    real(dp) :: e(3), f1(3), f2(3), f3(3), s
    integer :: m, nq, ng, ia, ib, j, i1, i2, st

    m = (p + 1)*(p + 2)/2
    call far_setup(deg, p, nq, bq, wq, nw)
    ng = max(1, min(max_gauss, (deg + 2)/2))
    call pm_gauss_1d(ng, tg, wg, st)
    i1 = 1 + mod(l, 3)
    i2 = 1 + mod(i1, 3)
    be(:, 1:ng) = 0
    be(i1, 1:ng) = 1 - tg(1:ng)
    be(i2, 1:ng) = tg(1:ng)
    call weighted_shapes(p, ng, be, wg, ne)

    ! Nodes relative to pt(:, i1), x = t e on edge; s = |e| |T'|/(4 pi).
    e = pt(:, i2) - pt(:, i1)
    f1 = ps(:, 1) - pt(:, i1)
    f2 = ps(:, 2) - ps(:, 1)
    f3 = ps(:, 3) - ps(:, 1)
    s = 0.5_dp*norm2(e)*norm2(cross3(f2, f3))/pi4
    do j = 1, 3
      x(1:ng, j) = tg(1:ng)*e(j)
      y(1:nq, j) = f1(j) + bq(2, 1:nq)*f2(j) + bq(3, 1:nq)*f3(j)
    end do
    h(1:ng, 1:m, :) = 0
    do ib = 1, nq
      do ia = 1, ng
        r(ia) = sqrt((x(ia, 1) - y(ib, 1))**2 + (x(ia, 2) - y(ib, 2))**2 + &
             (x(ia, 3) - y(ib, 3))**2)
      end do
      call pm_eik(k, r, ng, er, ei)
      r(1:ng) = 1/r(1:ng)
      er(1:ng) = er(1:ng)*r(1:ng)
      ei(1:ng) = ei(1:ng)*r(1:ng)
      do j = 1, m
        h(1:ng, j, 1) = h(1:ng, j, 1) + nw(j, ib)*er(1:ng)
        h(1:ng, j, 2) = h(1:ng, j, 2) + nw(j, ib)*ei(1:ng)
      end do
    end do
    b(1:m, 1:m) = 0
    do j = 1, m
      do ia = 1, ng
        b(1:m, j) = b(1:m, j) + (s*ne(1:m, ia))*cmplx(h(ia, j, 1), h(ia, j, 2), dp)
      end do
    end do

! Finished
    return
  end subroutine pm_far_edge


!=========================================================================================
! Triangle rule, degree d = max(1, min(deg, pm_far_maxdeg)): nodes bq(:, 1:nq), weights
! wq (sum 1); Dunavant for d <= 17, else node-elimination rule of next even degree
! (a third fewer points than Gauss product).

  pure subroutine far_rule(deg, nq, bq, wq)
    implicit none

! Parameters
    integer, value :: deg
    integer, intent(out) :: nq
    real(dp), intent(out) :: bq(:, :), wq(:)

! Local variables
    integer :: d, rd, st

    d = max(1, min(deg, pm_far_maxdeg))
    if (d.le.pm_tri_table_max_degree) then
      call pm_tri_dunavant(d, rd, nq, bq, wq, st)
      wq(1:nq) = wq(1:nq)/sum(wq(1:nq))
    else
      call pm_tri_orbits(d, rd, nq, bq, wq, st)
    end if

! Finished
    return
  end subroutine far_rule


!=========================================================================================
! Rule of degree deg with order-p weighted shapes; from tables when filled.

  pure subroutine far_setup(deg, p, nq, bq, wq, nw)
    implicit none

! Parameters
    integer, value :: deg, p
    integer, intent(out) :: nq
    real(dp), intent(out) :: bq(:, :), wq(:), nw(:, :)

! Local variables
    integer :: d, i, m

    d = pm_far_rule_degree(deg)
    if (table_ready .and. d.le.pm_tri_table_max_degree) then
      i = findloc(table_degrees, d, 1)
      m = (p + 1)*(p + 2)/2
      nq = table_nq(i)
      bq(:, 1:nq) = table_bq(:, 1:nq, i)
      wq(1:nq) = table_wq(1:nq, i)
      nw(1:m, 1:nq) = table_nw(1:m, 1:nq, p, i)
    else
      call far_rule(deg, nq, bq, wq)
      call weighted_shapes(p, nq, bq, wq, nw)
    end if

! Finished
    return
  end subroutine far_setup


!=========================================================================================
! Fills rule tables (once, before first evaluation on any thread).

  subroutine pm_far_tables() bind(c, name='pm_far_tables')
    implicit none

! Local variables
    integer :: i, p

    do i = 1, table_rules
      call far_rule(table_degrees(i), table_nq(i), table_bq(:, :, i), table_wq(:, i))
      do p = 1, 3
        call weighted_shapes(p, table_nq(i), table_bq(:, :, i), table_wq(:, i), &
             table_nw(:, :, p, i))
      end do
    end do
    table_ready = .true.

! Finished
    return
  end subroutine pm_far_tables


!=========================================================================================
! Degree far_rule uses for deg; equal degree = same rule.

  pure integer function pm_far_rule_degree(deg)
    implicit none

! Parameters
    integer, value :: deg

    pm_far_rule_degree = max(1, min(deg, pm_far_maxdeg))
    if (pm_far_rule_degree.le.pm_tri_table_max_degree) then
      pm_far_rule_degree = pm_tri_dunavant_degree(pm_far_rule_degree)
    else
      pm_far_rule_degree = pm_tri_orbits_degree(pm_far_rule_degree)
    end if

! Finished
    return
  end function pm_far_rule_degree


!=========================================================================================
! nw(j, i) = wq(i) N_j(bq(:, i)), i <= n, pm_shapes node order.

  pure subroutine weighted_shapes(p, n, bq, wq, nw)
    implicit none

! Parameters
    integer, value :: p, n
    real(dp), intent(in) :: bq(:, :), wq(:)
    real(dp), intent(out) :: nw(:, :)

! Local variables
    real(dp) :: t(3), f(0:3, 3)
    integer :: abc(3, pm_max_shapes), i, j, st

    call pm_shape_nodes(p, abc, st)
    f(0, :) = 1
    do i = 1, n
      t = p*bq(:, i)
      f(1, :) = t
      f(2, :) = t*(t - 1)/2
      f(3, :) = f(2, :)*(t - 2)/3
      do j = 1, (p + 1)*(p + 2)/2
        nw(j, i) = wq(i)*f(abc(1, j), 1)*f(abc(2, j), 2)*f(abc(3, j), 3)
      end do
    end do

! Finished
    return
  end subroutine weighted_shapes


!=========================================================================================
! er + i ei = exp(ikr), r(1:n): Taylor after reducing Re(k) r mod pi/2, -Im(k) r mod
! ln 2; libm-free so loops vectorise.  exp if |k| r > 1e8 or |Im k| r > 440.

  pure subroutine pm_eik(k, r, n, er, ei)
    implicit none

! Parameters
    complex(dp), value :: k
    integer, value :: n
    real(dp), intent(in) :: r(n)
    real(dp), intent(out) :: er(n), ei(n)

! Local variables
    real(dp), parameter :: two_over_pi = 6.36619772367581382433e-01_dp
    real(dp), parameter :: pio2_hi = 1.57079632673412561417e+00_dp
    real(dp), parameter :: pio2_lo = 6.07710050650619224932e-11_dp
    real(dp), parameter :: inv_ln2 = 1.44269504088896338700_dp
    real(dp), parameter :: ln2_hi = 6.93147180369123816490e-01_dp
    real(dp), parameter :: ln2_lo = 1.90821492927058770002e-10_dp
    complex(dp) :: z
    real(dp) :: kr, ki, t, u, u2, sn, cs, e, rmax
    integer :: i, q

    kr = real(k, dp)
    ki = aimag(k)
    if (n.lt.1) return
    rmax = 0
    do i = 1, n
      rmax = max(rmax, abs(r(i)))
    end do
    if (abs(k)*rmax.gt.1.0e8_dp .or. abs(ki)*rmax.gt.440) then
      do i = 1, n
        z = exp(cmplx(-ki*r(i), kr*r(i), dp))
        er(i) = real(z, dp)
        ei(i) = aimag(z)
      end do
      return
    end if

    ! cos t + i sin t, t = Re(k) r, from u = t - q pi/2 and quadrant q.
    if (abs(kr).gt.0) then
      do i = 1, n
        t = kr*r(i)
        q = int(t*two_over_pi + sign(0.5_dp, t))
        u = (t - q*pio2_hi) - q*pio2_lo
        u2 = u*u
        sn = u*(1 + u2*(-1/6.0_dp + u2*(1/120.0_dp + u2*(-1/5040.0_dp + &
             u2*(1/362880.0_dp + u2*(-1/39916800.0_dp + u2*(1/6227020800.0_dp + &
             u2*(-1/1307674368000.0_dp + u2*(1/355687428096000.0_dp)))))))))
        cs = 1 + u2*(-0.5_dp + u2*(1/24.0_dp + u2*(-1/720.0_dp + u2*(1/40320.0_dp + &
             u2*(-1/3628800.0_dp + u2*(1/479001600.0_dp + u2*(-1/87178291200.0_dp + &
             u2*(1/20922789888000.0_dp))))))))
        t = merge(cs, sn, iand(q, 1).eq.1)
        u = merge(-sn, cs, iand(q, 1).eq.1)
        ei(i) = merge(-t, t, iand(q, 2).eq.2)
        er(i) = merge(-u, u, iand(q, 2).eq.2)
      end do
    else
      er = 1
      ei = 0
    end if

    ! Scale by exp(t) = exp(u) 2^q, t = -Im(k) r, u = t - q ln 2 (2^q bitwise).
    if (abs(ki).gt.0) then
      do i = 1, n
        t = -ki*r(i)
        q = int(t*inv_ln2 + sign(0.5_dp, t))
        u = (t - q*ln2_hi) - q*ln2_lo
        e = 1 + u*(1 + u*(0.5_dp + u*(1/6.0_dp + u*(1/24.0_dp + u*(1/120.0_dp + &
             u*(1/720.0_dp + u*(1/5040.0_dp + u*(1/40320.0_dp + u*(1/362880.0_dp + &
             u*(1/3628800.0_dp + u*(1/39916800.0_dp + u*(1/479001600.0_dp + &
             u*(1/6227020800.0_dp)))))))))))))
        e = e*transfer(ishft(int(q + 1023, int64), 52), 1.0_dp)
        er(i) = e*er(i)
        ei(i) = e*ei(i)
      end do
    end if

! Finished
    return
  end subroutine pm_eik

end module pm_far
