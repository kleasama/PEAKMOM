! Far-pair moments A, C (triangle x triangle), B (edge x triangle): symmetric triangle
! rules, a-priori degree model, libm-free exp(ikr) over strips.

module pm_far
! Constants
  use, intrinsic :: iso_c_binding, only: c_intptr_t, c_loc
  use, intrinsic :: iso_fortran_env, only: int64
  use pm_kinds, only: dp, pi4
! Interfaces
  use pm_shapes, only: pm_max_shapes
  use pm_quadrature, only: pm_tri_max_degree, pm_tri_b, pm_tri_w, pm_tri_index, &
       pm_gauss_1d
  use pm_tables, only: tri_start, far_ng, far_nw1, far_nw2, far_nw3, far_ne1, far_ne2, &
       far_ne3
  use pm_geom, only: cross3

  implicit none

! Private by default.
  private

! Public entities.
  public :: pm_far_tri
  public :: pm_far_edge
  public :: pm_far_rule_degree
  public :: pm_eik

! Constant definitions
! Max Gauss points per edge direction, max rule degree, max triangle-rule points,
! observation points per exp(ikR) strip.
  integer, parameter :: max_gauss = far_ng
  integer, parameter :: pm_far_maxdeg = pm_tri_max_degree
  integer, parameter :: max_points = 294
  integer, parameter :: strip_len = 32
! Max observation points of pairs done together (>= max_points).
  integer, parameter :: max_obs = 512
! Weighted shapes of triangle and edge rules: far_nw<p>, far_ne<p> (pm_tables).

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
    real(dp) :: bq(3, max_points), nw(pm_max_shapes, max_points)
    real(dp) :: y(max_points, 3)
    real(dp) :: tg(max_gauss), wg(max_gauss)
    real(dp) :: ne(pm_max_shapes, max_gauss), h(max_gauss, pm_max_shapes, 2)
    real(dp) :: x(max_gauss, 3), r(max_gauss), er(max_gauss), ei(max_gauss)
    real(dp) :: e(3), f1(3), f2(3), f3(3), s
    integer :: m, nq, ng, ia, ib, j, i1, i2, st, k0

    m = (p + 1)*(p + 2)/2
    call far_setup(deg, p, nq, bq, nw)
    ng = max(1, min(max_gauss, (deg + 2)/2))
    call pm_gauss_1d(ng, tg, wg, st)
    i1 = 1 + mod(l, 3)
    i2 = 1 + mod(i1, 3)
    k0 = ng*(ng - 1)/2
    select case (p)
    case (1)
      ne(1:3, 1:ng) = far_ne1(3*l - 2:3*l, k0 + 1:k0 + ng)
    case (2)
      ne(1:6, 1:ng) = far_ne2(6*l - 5:6*l, k0 + 1:k0 + ng)
    case default
      ne(1:10, 1:ng) = far_ne3(10*l - 9:10*l, k0 + 1:k0 + ng)
    end select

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
! Symmetric rule of degree pm_far_rule_degree(deg): nodes bq(:, 1:nq), order-p weighted
! shapes nw(1:m, 1:nq).

  pure subroutine far_setup(deg, p, nq, bq, nw)
    implicit none

! Parameters
    integer, value :: deg, p
    integer, intent(out) :: nq
    real(dp), intent(out) :: bq(:, :), nw(:, :)

! Local variables
    integer :: r, rd, i0

    call pm_tri_index(max(1, min(deg, pm_far_maxdeg)), r, rd)
    i0 = tri_start(r) - 1
    nq = tri_start(r + 1) - tri_start(r)
    bq(:, 1:nq) = pm_tri_b(:, i0 + 1:i0 + nq)
    select case (p)
    case (1)
      nw(1:3, 1:nq) = far_nw1(:, i0 + 1:i0 + nq)
    case (2)
      nw(1:6, 1:nq) = far_nw2(:, i0 + 1:i0 + nq)
    case default
      nw(1:10, 1:nq) = far_nw3(:, i0 + 1:i0 + nq)
    end select

! Finished
    return
  end subroutine far_setup


!=========================================================================================
! Rule degree far_setup uses for deg; equal degree = same rule.

  pure integer function pm_far_rule_degree(deg)
    implicit none

! Parameters
    integer, value :: deg

! Local variables
    integer :: r

    call pm_tri_index(max(1, min(deg, pm_far_maxdeg)), r, pm_far_rule_degree)

! Finished
    return
  end function pm_far_rule_degree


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
    if ((kr*kr + ki*ki)*(rmax*rmax).gt.1.0e16_dp .or. abs(ki)*rmax.gt.440) then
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
