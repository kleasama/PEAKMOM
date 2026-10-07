! Closed-form static potentials of the nodal shapes of order p <= 3 on a flat triangle:
! the monomial moments int u^a v^b R^q about the projection of the field point are reduced
! to closed-form edge integrals.  Every step runs over a strip of field points, lane by
! lane in the first dimension, so that the frame of the triangle and the shape nodes are
! built once for the strip.

module pm_static
! Constants
  use pm_kinds, only: dp
! Interfaces
  use pm_geom, only: cross3, tri_normal
  use pm_quadrature, only: pm_flog, pm_fatan2

  implicit none

! Declare all entities private by default.
  private

! Declare the public entities.
  public :: pm_static_eval
  public :: pm_static_lanes

! Parameters
  integer, parameter :: pm_static_lanes = 8

contains

!=========================================================================================
! s0(i, j) = int N_j/R, sr(i, q, j) = int N_j R^(2q-1) (q = 1..3) and sd(i, j) =
! int N_j w/R^3 over triangle ps for the shapes N_j of order p with node exponents abc, at
! the field points xs(i, :) of a strip; R = |x - y|, w = (x - y).n with n the unit normal
! of ps (sd = 0 for a point in the plane of ps).  Every lane must hold a point.

  pure subroutine pm_static_eval(xs, ps, p, abc, s0, sr, sd)
    implicit none

! Parameters
    real(dp), intent(in) :: xs(pm_static_lanes, 3), ps(3, 3)
    integer, value :: p
    integer, intent(in) :: abc(3, 10)
    real(dp), intent(out) :: s0(:, :), sr(:, :, :), sd(:, :)

! Local variables
    integer, parameter :: nx = pm_static_lanes
    real(dp) :: e1(3), e2(3), nrm(3)
    real(dp), dimension(nx) :: w, om, a2, t1, t2, tn, mo1, mo2, p0, f1, f2, sm, sq
    real(dp), dimension(nx) :: rm, rp, r02, lg
    real(dp) :: q(nx, 2, 3), r(nx, 3, 3), mu(nx, 3), mv(nx, 3), pm0(nx, 3), c(nx, 0:2)
    real(dp) :: jm1(nx, 0:2, 3), j1(nx, 0:2, 3), j3(nx, 0:2, 3), j5(nx, 0:2, 3)
    real(dp) :: j7(nx, 0:2, 3), j9(nx, 3)
    real(dp) :: em1(nx, 0:2, 0:2, 3), ep1(nx, 0:2, 0:2, 3), ep3(nx, 0:2, 0:2, 3)
    real(dp) :: ep5(nx, 0:2, 0:2, 3), ep7(nx, 0:2, 0:2, 3)
    real(dp) :: wm3(nx, 0:3, 0:3), mm1(nx, 0:3, 0:3), mp1(nx, 0:3, 0:3), mp3(nx, 0:3, 0:3)
    real(dp) :: mp5(nx, 0:3, 0:3), mp7(nx, 0:1, 0:1), cf(nx, 0:3, 0:3, 10)
    integer :: l, lb, a, b, d, i, j, mj, nq

    ! Vertices q(i, :, l) in the frame (e1, e2) about the projection of point i, and a2 =
    ! 2 area of ps.
    nrm = tri_normal(ps)
    e1 = ps(:, 2) - ps(:, 1)
    e1 = e1/norm2(e1)
    e2 = cross3(nrm, e1)
    w = (xs(:, 1) - ps(1, 1))*nrm(1) + (xs(:, 2) - ps(2, 1))*nrm(2) &
         + (xs(:, 3) - ps(3, 1))*nrm(3)
    do l = 1, 3
      do i = 1, 3
        r(:, i, l) = ps(i, l) - xs(:, i)
      end do
      q(:, 1, l) = r(:, 1, l)*e1(1) + r(:, 2, l)*e1(2) + r(:, 3, l)*e1(3)
      q(:, 2, l) = r(:, 1, l)*e2(1) + r(:, 2, l)*e2(2) + r(:, 3, l)*e2(3)
    end do
    a2 = (q(:, 1, 2) - q(:, 1, 1))*(q(:, 2, 3) - q(:, 2, 1)) &
         - (q(:, 2, 2) - q(:, 2, 1))*(q(:, 1, 3) - q(:, 1, 1))

    ! Edge l from q(i, :, l) to q(i, :, lb): points f + s t, s in [sm, sq], outward normal
    ! mo, R^2 = r02 + s^2; jm1(i, a, l), j1, ..., j9 = int s^a R^d ds (d = -1, 1, ..., 9)
    ! and em1(i, a, b, l), ep1, ..., ep7 = int u^a v^b R^d ds with (u, v) = f + s t, for
    ! a, a + b <= nq = p - 1.
    nq = p - 1
    j9 = 0
    do l = 1, 3
      lb = mod(l, 3) + 1
      t1 = q(:, 1, lb) - q(:, 1, l)
      t2 = q(:, 2, lb) - q(:, 2, l)
      tn = sqrt(t1*t1 + t2*t2)
      t1 = t1/tn
      t2 = t2/tn
      mo1 = t2
      mo2 = -t1
      p0 = q(:, 1, l)*mo1 + q(:, 2, l)*mo2
      f1 = p0*mo1
      f2 = p0*mo2
      sm = q(:, 1, l)*t1 + q(:, 2, l)*t2
      sq = q(:, 1, lb)*t1 + q(:, 2, lb)*t2
      r02 = p0*p0 + w*w
      rm = sqrt(r02 + sm*sm)
      rp = sqrt(r02 + sq*sq)
      ! The argument of the logarithm by the signs of the edge parameters: the form that
      ! does not cancel for an edge ahead of, behind, or across the projection (the
      ! unselected forms may divide by zero, hence the guards).
      lg = pm_flog(merge((sq + rp)/max(sm + rm, tiny(1.0_dp)), &
           merge((rm - sm)/max(rp - sq, tiny(1.0_dp)), &
           (sq + rp)*(rm - sm)/max(r02, tiny(1.0_dp)), sq.le.0.0_dp), sm.ge.0.0_dp))
      jm1(:, 0, l) = lg
      j1(:, 0, l) = 0.5_dp*(sq*rp - sm*rm + r02*lg)
      j3(:, 0, l) = 0.25_dp*(sq*rp**3 - sm*rm**3 + 3*r02*j1(:, 0, l))
      j5(:, 0, l) = (sq*rp**5 - sm*rm**5 + 5*r02*j3(:, 0, l))/6
      j7(:, 0, l) = (sq*rp**7 - sm*rm**7 + 7*r02*j5(:, 0, l))/8
      if (nq.ge.1) then
        jm1(:, 1, l) = rp - rm
        j1(:, 1, l) = (rp**3 - rm**3)/3
        j3(:, 1, l) = (rp**5 - rm**5)/5
        j5(:, 1, l) = (rp**7 - rm**7)/7
        j7(:, 1, l) = (rp**9 - rm**9)/9
      end if
      if (nq.ge.2) then
        jm1(:, 2, l) = 0.5_dp*(sq*rp - sm*rm - r02*lg)
        j1(:, 2, l) = 0.25_dp*(sq*rp**3 - sm*rm**3 - r02*j1(:, 0, l))
        j3(:, 2, l) = (sq*rp**5 - sm*rm**5 - r02*j3(:, 0, l))/6
        j5(:, 2, l) = (sq*rp**7 - sm*rm**7 - r02*j5(:, 0, l))/8
        j7(:, 2, l) = (sq*rp**9 - sm*rm**9 - r02*j7(:, 0, l))/10
        j9(:, l) = (sq*rp**9 - sm*rm**9 + 9*r02*j7(:, 0, l))/10
      end if
      mu(:, l) = mo1
      mv(:, l) = mo2
      pm0(:, l) = p0
      do a = 0, nq
        do b = 0, nq - a
          call binom(f1, f2, t1, t2, a, b, c)
          call contract(c, jm1(:, :, l), a + b, em1(:, a, b, l))
          call contract(c, j1(:, :, l), a + b, ep1(:, a, b, l))
          call contract(c, j3(:, :, l), a + b, ep3(:, a, b, l))
          call contract(c, j5(:, :, l), a + b, ep5(:, a, b, l))
          call contract(c, j7(:, :, l), a + b, ep7(:, a, b, l))
        end do
      end do
    end do

    ! Moments M^d_ab = int u^a v^b R^d (mm1 = M^-1, mp1 = M^1, ..., wm3 = w M^-3) from
    ! div(rho R^d) = (2 + d) R^d - d w^2 R^(d-2) and d/du R^(d+2) = (d + 2) u R^d,
    ! starting from the solid angle om = w M^-3_00 of the triangle at the point.
    rm = sqrt(r(:, 1, 1)**2 + r(:, 2, 1)**2 + r(:, 3, 1)**2)
    rp = sqrt(r(:, 1, 2)**2 + r(:, 2, 2)**2 + r(:, 3, 2)**2)
    r02 = sqrt(r(:, 1, 3)**2 + r(:, 2, 3)**2 + r(:, 3, 3)**2)
    mo1 = r(:, 2, 2)*r(:, 3, 3) - r(:, 3, 2)*r(:, 2, 3)
    mo2 = r(:, 3, 2)*r(:, 1, 3) - r(:, 1, 2)*r(:, 3, 3)
    p0 = r(:, 1, 2)*r(:, 2, 3) - r(:, 2, 2)*r(:, 1, 3)
    sm = r(:, 1, 1)*mo1 + r(:, 2, 1)*mo2 + r(:, 3, 1)*p0
    t1 = r(:, 1, 1)*r(:, 1, 2) + r(:, 2, 1)*r(:, 2, 2) + r(:, 3, 1)*r(:, 3, 2)
    t2 = r(:, 1, 1)*r(:, 1, 3) + r(:, 2, 1)*r(:, 2, 3) + r(:, 3, 1)*r(:, 3, 3)
    tn = r(:, 1, 2)*r(:, 1, 3) + r(:, 2, 2)*r(:, 2, 3) + r(:, 3, 2)*r(:, 3, 3)
    sq = rm*rp*r02 + t1*r02 + t2*rp + tn*rm
    om = merge(-2*pm_fatan2(sm, sq), 0.0_dp, abs(w).gt.0.0_dp)
    wm3 = 0
    mm1 = 0
    mp1 = 0
    mp3 = 0
    mp5 = 0
    wm3(:, 0, 0) = om
    mm1(:, 0, 0) = suml(pm0, jm1(:, 0, :)) - abs(w)*abs(om)
    mp1(:, 0, 0) = (suml(pm0, j1(:, 0, :)) + w*w*mm1(:, 0, 0))/3
    mp3(:, 0, 0) = (suml(pm0, j3(:, 0, :)) + 3*w*w*mp1(:, 0, 0))/5
    mp5(:, 0, 0) = (suml(pm0, j5(:, 0, :)) + 5*w*w*mp3(:, 0, 0))/7
    mp7(:, 0, 0) = (suml(pm0, j7(:, 0, :)) + 7*w*w*mp5(:, 0, 0))/9
    mp7(:, 1, 0) = suml(mu, j9)/9
    mp7(:, 0, 1) = suml(mv, j9)/9
    do d = 1, p
      do a = 0, d
        b = d - a
        if (a.gt.0) then
          wm3(:, a, b) = -w*(suml(mu, em1(:, a - 1, b, :)) - (a - 1)*get(mm1, a - 2, b))
          mm1(:, a, b) = suml(mu, ep1(:, a - 1, b, :)) - (a - 1)*get(mp1, a - 2, b)
          mp1(:, a, b) = (suml(mu, ep3(:, a - 1, b, :)) - (a - 1)*get(mp3, a - 2, b))/3
          mp3(:, a, b) = (suml(mu, ep5(:, a - 1, b, :)) - (a - 1)*get(mp5, a - 2, b))/5
          mp5(:, a, b) = (suml(mu, ep7(:, a - 1, b, :)) - (a - 1)*get(mp7, a - 2, b))/7
        else
          wm3(:, a, b) = -w*(suml(mv, em1(:, a, b - 1, :)) - (b - 1)*get(mm1, a, b - 2))
          mm1(:, a, b) = suml(mv, ep1(:, a, b - 1, :)) - (b - 1)*get(mp1, a, b - 2)
          mp1(:, a, b) = (suml(mv, ep3(:, a, b - 1, :)) - (b - 1)*get(mp3, a, b - 2))/3
          mp3(:, a, b) = (suml(mv, ep5(:, a, b - 1, :)) - (b - 1)*get(mp5, a, b - 2))/5
          mp5(:, a, b) = (suml(mv, ep7(:, a, b - 1, :)) - (b - 1)*get(mp7, a, b - 2))/7
        end if
      end do
    end do

    call shape_polys(p, q, a2, abc, cf, mj)
    do j = 1, mj
      s0(:, j) = 0
      sr(:, 1, j) = 0
      sr(:, 2, j) = 0
      sr(:, 3, j) = 0
      sd(:, j) = 0
      do b = 0, p
        do a = 0, p
          s0(:, j) = s0(:, j) + cf(:, a, b, j)*mm1(:, a, b)
          sr(:, 1, j) = sr(:, 1, j) + cf(:, a, b, j)*mp1(:, a, b)
          sr(:, 2, j) = sr(:, 2, j) + cf(:, a, b, j)*mp3(:, a, b)
          sr(:, 3, j) = sr(:, 3, j) + cf(:, a, b, j)*mp5(:, a, b)
          sd(:, j) = sd(:, j) + cf(:, a, b, j)*wm3(:, a, b)
        end do
      end do
    end do

! Finished
    return
  end subroutine pm_static_eval


!=========================================================================================
! Lane sum over the three edges, sum_l a(i, l) b(i, l).

  pure function suml(a, b) result(s)
    implicit none

! Parameters
    real(dp), intent(in) :: a(:, :), b(:, :)
    real(dp) :: s(pm_static_lanes)

    s = a(:, 1)*b(:, 1) + a(:, 2)*b(:, 2) + a(:, 3)*b(:, 3)

! Finished
    return
  end function suml


!=========================================================================================
! Moment mo(i, a, b) of the lanes, 0 when a or b is negative (mo may be narrower than b).

  pure function get(mo, a, b) result(g)
    implicit none

! Parameters
    real(dp), intent(in) :: mo(:, 0:, 0:)
    integer, value :: a, b
    real(dp) :: g(pm_static_lanes)

    g = 0
    if (a.ge.0 .and. b.ge.0) g = mo(:, a, b)

! Finished
    return
  end function get


!=========================================================================================
! e(i) = sum_a c(i, a) j(i, a) up to a = nab.

  pure subroutine contract(c, j, nab, e)
    implicit none

! Parameters
    real(dp), intent(in) :: c(pm_static_lanes, 0:2), j(pm_static_lanes, 0:2)
    integer, value :: nab
    real(dp), intent(out) :: e(pm_static_lanes)

! Local variables
    integer :: a

    e = c(:, 0)*j(:, 0)
    do a = 1, nab
      e = e + c(:, a)*j(:, a)
    end do

! Finished
    return
  end subroutine contract


!=========================================================================================
! Coefficients c(i, a) of (f1 + s t1)^a (f2 + s t2)^b = sum_a c(i, a) s^a, a + b <= 2.

  pure subroutine binom(f1, f2, t1, t2, a, b, c)
    implicit none

! Parameters
    real(dp), intent(in) :: f1(pm_static_lanes), f2(pm_static_lanes)
    real(dp), intent(in) :: t1(pm_static_lanes), t2(pm_static_lanes)
    integer, value :: a, b
    real(dp), intent(out) :: c(pm_static_lanes, 0:2)

! Local variables
    real(dp), dimension(pm_static_lanes, 0:2) :: u, v

    u = 0
    v = 0
    u(:, 0) = 1
    v(:, 0) = 1
    if (a.ge.1) then
      u(:, 0) = f1
      u(:, 1) = t1
    end if
    if (a.eq.2) then
      u(:, 0) = f1**2
      u(:, 1) = 2*f1*t1
      u(:, 2) = t1**2
    end if
    if (b.ge.1) then
      v(:, 0) = f2
      v(:, 1) = t2
    end if
    if (b.eq.2) then
      v(:, 0) = f2**2
      v(:, 1) = 2*f2*t2
      v(:, 2) = t2**2
    end if
    c(:, 0) = u(:, 0)*v(:, 0)
    c(:, 1) = u(:, 0)*v(:, 1) + u(:, 1)*v(:, 0)
    c(:, 2) = u(:, 0)*v(:, 2) + u(:, 1)*v(:, 1) + u(:, 2)*v(:, 0)

! Finished
    return
  end subroutine binom


!=========================================================================================
! Coefficients cf(i, a, b, j) of u^a v^b in the m shapes N_j of order p with node
! exponents abc, in the coordinates (u, v) where the vertices are q(i, :, 1:3); a2 is
! twice the triangle area.

  pure subroutine shape_polys(p, q, a2, abc, cf, m)
    implicit none

! Parameters
    integer, value :: p
    real(dp), intent(in) :: q(pm_static_lanes, 2, 3), a2(pm_static_lanes)
    integer, intent(in) :: abc(3, 10)
    real(dp), intent(out) :: cf(pm_static_lanes, 0:3, 0:3, 10)
    integer, intent(out) :: m

! Local variables
    integer, parameter :: nx = pm_static_lanes
    real(dp) :: lam(nx, 3, 3), g(nx, 3), fac(nx, 0:3, 0:3)
    integer :: j, i, k, l, lb, lc

    ! lambda_l = lam(i, 1, l) + lam(i, 2, l) u + lam(i, 3, l) v.
    do l = 1, 3
      lb = mod(l, 3) + 1
      lc = mod(lb, 3) + 1
      lam(:, 1, l) = (q(:, 1, lb)*q(:, 2, lc) - q(:, 2, lb)*q(:, 1, lc))/a2
      lam(:, 2, l) = (q(:, 2, lb) - q(:, 2, lc))/a2
      lam(:, 3, l) = (q(:, 1, lc) - q(:, 1, lb))/a2
    end do
    m = (p + 1)*(p + 2)/2
    ! N_j = product of the affine factors g = (p lambda_i - k)/(k + 1), k < abc(i, j).
    do j = 1, m
      cf(:, :, :, j) = 0
      cf(:, 0, 0, j) = 1
      do i = 1, 3
        do k = 0, abc(i, j) - 1
          g(:, 1) = (p*lam(:, 1, i) - real(k, dp))/(k + 1)
          g(:, 2) = p*lam(:, 2, i)/(k + 1)
          g(:, 3) = p*lam(:, 3, i)/(k + 1)
          call mulaff(cf(:, :, :, j), g, fac)
          fac(:, 3, 0) = cf(:, 2, 0, j)*p*lam(:, 2, i)/(k + 1)
          fac(:, 2, 1) = (cf(:, 2, 0, j)*p*lam(:, 3, i) + cf(:, 1, 1, j)*p*lam(:, 2, i)) &
               /(k + 1)
          fac(:, 1, 2) = (cf(:, 1, 1, j)*p*lam(:, 3, i) + cf(:, 0, 2, j)*p*lam(:, 2, i)) &
               /(k + 1)
          fac(:, 0, 3) = cf(:, 0, 2, j)*p*lam(:, 3, i)/(k + 1)
          cf(:, :, :, j) = fac
        end do
      end do
    end do

! Finished
    return
  end subroutine shape_polys


!=========================================================================================
! Product of sum c(i, a, b) u^a v^b and g(i, 1) + g(i, 2) u + g(i, 3) v on 0 <= a, b <= 2,
! exact in the terms of degree up to 2.

  pure subroutine mulaff(c, g, o)
    implicit none

! Parameters
    real(dp), intent(in) :: c(pm_static_lanes, 0:3, 0:3), g(pm_static_lanes, 3)
    real(dp), intent(out) :: o(pm_static_lanes, 0:3, 0:3)

! Local variables
    integer :: a, b

    o = 0
    do b = 0, 2
      do a = 0, 2
        o(:, a, b) = c(:, a, b)*g(:, 1)
      end do
    end do
    do a = 0, 1
      do b = 0, 1 - a
        o(:, a + 1, b) = o(:, a + 1, b) + c(:, a, b)*g(:, 2)
        o(:, a, b + 1) = o(:, a, b + 1) + c(:, a, b)*g(:, 3)
      end do
    end do

! Finished
    return
  end subroutine mulaff

end module pm_static
