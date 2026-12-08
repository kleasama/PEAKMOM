! Curved near route: potentials of the functions of a quadratic triangle T' at a point x.
! Handbook section 12.2.  Kernels 4 pi g = e^(ikR)/R and 4 pi g'/R; odd powers of R by the
! series about the nearest point u0 (three Newton steps, centred):
!   R^2 = R0^2 + c3 + c4,  R0^2 = w^2 + |s|^2,  s = L^T (u - u0),  G = L L^T.
! Terms c3^i c4^l R0^d in closed form (static moments M^d_ab of the image triangle T*, no
! division by w^2 or r_l^2), remainder by a fixed rule on T'.

module pm_cnear
! Constants
  use pm_kinds, only: dp, pi4
! Interfaces
  use pm_shapes, only: pm_max_shapes, pm_shape_nodes
  use pm_quadrature, only: pm_gauss_1d, pm_gauss_max_n, pm_flog, pm_fatan2
  use pm_geom, only: cross3
  use pm_far, only: pm_eik
  use pm_compose, only: pm_max_bf

  implicit none

! Private by default.
  private

! Public entities.
  public :: pm_cnear_src
  public :: pm_cnear_setup
  public :: pm_cnear_potentials
  public :: pm_cnear_static
  public :: pm_cnear_rem_max
  public :: pm_cnear_gmax, pm_cnear_nd

! Constant definitions
! Weight degrees p + 1 (g) and p + 3 (g'/R); monomials u^a v^b, index (a + b)(a + b + 1)/2
! + b + 1.
  integer, parameter :: wmax = 6
  integer, parameter :: nm = (wmax + 1)*(wmax + 2)/2
! Remainder rule: at most pm_cnear_rem_max points per dimension.
  integer, parameter :: pm_cnear_rem_max = 32
  integer, parameter :: nrm = pm_cnear_rem_max**2
! Static moments M^d_ab: d = 2 id - 11, id = 0 .. nd; a + b <= gmax.
  integer, parameter :: pm_cnear_nd = 10
  integer, parameter :: pm_cnear_gmax = 18
  integer, parameter :: nd = pm_cnear_nd, gmax = pm_cnear_gmax
! Edge integrals J^d_c: d = 2 jd - 9, jd = 0 .. nj.
  integer, parameter :: nj = 10
! Edge series, eq. (12.14) second line: if r^2 < series_u R^2 at the near end.
  real(dp), parameter :: series_u = 0.2_dp
  integer, parameter :: series_terms = 24
  real(dp), parameter :: w_min = 1.0e-150_dp
! Newton steps of the nearest point.
  integer, parameter :: newton = 3
! Series terms at the frozen levels Q = 2 (g), Q = 1 (g'/R), eq. (12.11): group, power d
! of R0, powers of c3 and c4, coefficient.  Groups: 1 g, a_-1 = 1; 2 g, a_1 = -k^2/2;
! 3 g'/R, a_-3 = -1; 4 g'/R, a_-1 = -k^2/2; 5 g'/R, a_1 = k^4/8.
  integer, parameter :: nterm = 22, nterm_g = 8, ngroup = 5
  integer, parameter :: tg(nterm) = [1, 1, 1, 1, 1, 1, 2, 2, 3, 3, 3, 3, 3, 3, 3, 3, 3, &
       4, 4, 4, 4, 5]
  integer, parameter :: td(nterm) = [-1, -3, -5, -7, -3, -5, 1, -1, -3, -5, -7, -9, -11, &
       -5, -7, -9, -7, -1, -3, -5, -3, 1]
  integer, parameter :: ti(nterm) = [0, 1, 2, 3, 0, 1, 0, 1, 0, 1, 2, 3, 4, 0, 1, 2, 0, &
       0, 1, 2, 0, 0]
  integer, parameter :: tl(nterm) = [0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 2, &
       0, 0, 0, 1, 0]
  real(dp), parameter :: tc(nterm) = [1.0_dp, -0.5_dp, 0.375_dp, -0.3125_dp, -0.5_dp, &
       0.75_dp, 1.0_dp, 0.5_dp, 1.0_dp, -1.5_dp, 1.875_dp, -2.1875_dp, 2.4609375_dp, &
       -1.5_dp, 3.75_dp, -6.5625_dp, 1.875_dp, 1.0_dp, -0.5_dp, 0.375_dp, -0.5_dp, 1.0_dp]
! Form c3^i c4^l: number fid(i, l), degree 3 i + 4 l <= fmax.
  integer, parameter :: nform = 9, fmax = 12
  integer, parameter :: fid(0:4, 0:2) = reshape([1, 2, 3, 4, 5, 6, 8, 9, 0, 0, 7, 0, 0, &
       0, 0], [5, 3])

! Type definitions
! Source triangle of a pair: map coefficients c, flat projection (e, gi), second
! derivatives h, quartic c4; monomial coefficients wf (J fh, dh; degree p + 1) and wy
! (y x J fh, y dh; degree p + 3) of the nbf functions; remainder rule ur, wr, yr = y(ur),
! mv = monomials at ur; degree range lo .. hi of M^d_ab per d; grad: g'/R wanted.
  type pm_cnear_src
    integer :: p = 0, nbf = 0, nr = 0, n1 = 0, n3 = 0
    logical :: grad = .false.
    complex(dp) :: k
    real(dp) :: c(3, 6), e(3, 2), gi(3), h(3, 3), c4(0:4)
    real(dp) :: wf(4, nm, pm_max_bf), wy(6, nm, pm_max_bf)
    real(dp) :: ur(2, nrm), wr(nrm), yr(3, nrm), mv(nm, nrm)
    integer :: lo(0:nd), hi(0:nd)
  end type pm_cnear_src

contains

!=========================================================================================
! Monomial index of u^a v^b.

  pure integer function mi(a, b)
    implicit none

! Parameters
    integer, value :: a, b

    mi = (a + b)*(a + b + 1)/2 + b + 1

! Finished
    return
  end function mi


!=========================================================================================
! c = a b for polynomials in (u, v) as monomial vectors; degrees da, db.

  pure subroutine pmul(a, da, b, db, c)
    implicit none

! Parameters
    real(dp), intent(in) :: a(nm), b(nm)
    integer, value :: da, db
    real(dp), intent(out) :: c(nm)

! Local variables
    integer :: a1, a2, b1, b2, i

    c = 0
    do a1 = 0, da
      do a2 = 0, da - a1
        do b1 = 0, db
          do b2 = 0, db - b1
            i = mi(a1 + b1, a2 + b2)
            c(i) = c(i) + a(mi(a1, a2))*b(mi(b1, b2))
          end do
        end do
      end do
    end do

! Finished
    return
  end subroutine pmul


!=========================================================================================
! Source data of a pair: map c (3, 6), degree p, nbf functions with reference tables fh
! (2, m, nbf), dh (m, nbf) at the Lagrange nodes, wavenumber k, remainder rule nrem x
! nrem, grad: gradient kernel wanted.

  pure subroutine pm_cnear_setup(c, p, nbf, fh, dh, k, nrem, grad, src)
    implicit none

! Parameters
    real(dp), intent(in) :: c(3, 6)
    integer, value :: p, nbf
    real(dp), intent(in) :: fh(:, :, :), dh(:, :)
    complex(dp), value :: k
    integer, value :: nrem
    logical, value :: grad
    type(pm_cnear_src), intent(out) :: src

! Local variables
    integer, parameter :: ms = pm_max_shapes
    real(dp) :: g(pm_gauss_max_n), gw(pm_gauss_max_n), vm(ms, 2*ms), piv, f
    real(dp) :: j1(nm, 3), j2(nm, 3), yy(nm, 3), f1(nm), f2(nm), fd(nm), jf(nm, 3)
    real(dp) :: t1(nm), t2(nm), a11, a12, a22, det, u, v
    integer :: abc(3, ms), m, i, j, q, a, b, ib, ic, i1, i2, st, n, d, deg

    src%p = p
    src%nbf = nbf
    src%k = k
    src%grad = grad
    src%c = c
    src%n1 = (p + 2)*(p + 3)/2
    src%n3 = (p + 4)*(p + 5)/2
    ! Flat projection on the chord triangle: u = gi e^T (x - c1).
    src%e(:, 1) = c(:, 2) + c(:, 4)
    src%e(:, 2) = c(:, 3) + c(:, 6)
    a11 = dot_product(src%e(:, 1), src%e(:, 1))
    a12 = dot_product(src%e(:, 1), src%e(:, 2))
    a22 = dot_product(src%e(:, 2), src%e(:, 2))
    det = a11*a22 - a12*a12
    src%gi = [a22, -a12, a11]/det
    ! Second derivatives y_uu, y_uv, y_vv; c4 = |H[rho, rho]|^2/4.
    src%h(:, 1) = 2*c(:, 4)
    src%h(:, 2) = c(:, 5)
    src%h(:, 3) = 2*c(:, 6)
    src%c4(0) = dot_product(src%h(:, 1), src%h(:, 1))/4
    src%c4(1) = dot_product(src%h(:, 1), src%h(:, 2))
    src%c4(2) = dot_product(src%h(:, 2), src%h(:, 2)) + &
         dot_product(src%h(:, 1), src%h(:, 3))/2
    src%c4(3) = dot_product(src%h(:, 2), src%h(:, 3))
    src%c4(4) = dot_product(src%h(:, 3), src%h(:, 3))/4

    ! Inverse of the node matrix vm(j, i) = monomial i at node j (Gauss-Jordan, pivots).
    m = (p + 1)*(p + 2)/2
    call pm_shape_nodes(p, abc, st)
    vm = 0
    do j = 1, m
      u = real(abc(2, j), dp)/p
      v = real(abc(3, j), dp)/p
      do a = 0, p
        do b = 0, p - a
          vm(j, mi(a, b)) = u**a*v**b
        end do
      end do
      vm(j, m + j) = 1
    end do
    do i = 1, m
      q = i - 1 + maxloc(abs(vm(i:m, i)), 1)
      f1(1:2*m) = vm(i, 1:2*m)
      vm(i, 1:2*m) = vm(q, 1:2*m)
      vm(q, 1:2*m) = f1(1:2*m)
      piv = 1/vm(i, i)
      vm(i, 1:2*m) = piv*vm(i, 1:2*m)
      do j = 1, m
        if (j.eq.i) cycle
        f = vm(j, i)
        vm(j, 1:2*m) = vm(j, 1:2*m) - f*vm(i, 1:2*m)
      end do
    end do

    ! Polynomials of the map: tangents j1, j2 (degree 1), point yy (degree 2).
    j1 = 0
    j2 = 0
    yy = 0
    do ic = 1, 3
      j1(1, ic) = c(ic, 2)
      j1(2, ic) = 2*c(ic, 4)
      j1(3, ic) = c(ic, 5)
      j2(1, ic) = c(ic, 3)
      j2(2, ic) = c(ic, 5)
      j2(3, ic) = 2*c(ic, 6)
      yy(1:6, ic) = c(ic, 1:6)
    end do
    ! Weights: J fh and dh (degree p + 1); y x J fh and y dh (degree p + 3).
    do ib = 1, nbf
      f1 = 0
      f2 = 0
      fd = 0
      do i = 1, m
        f1(i) = dot_product(vm(i, m + 1:2*m), fh(1, 1:m, ib))
        f2(i) = dot_product(vm(i, m + 1:2*m), fh(2, 1:m, ib))
        fd(i) = dot_product(vm(i, m + 1:2*m), dh(1:m, ib))
      end do
      do ic = 1, 3
        call pmul(j1(:, ic), 1, f1, p, t1)
        call pmul(j2(:, ic), 1, f2, p, t2)
        jf(:, ic) = t1 + t2
        src%wf(ic, :, ib) = jf(:, ic)
        call pmul(yy(:, ic), 2, fd, p, t1)
        src%wy(3 + ic, :, ib) = t1
      end do
      src%wf(4, :, ib) = fd
      do ic = 1, 3
        i1 = mod(ic, 3) + 1
        i2 = mod(ic + 1, 3) + 1
        call pmul(yy(:, i1), 2, jf(:, i2), p + 1, t1)
        call pmul(yy(:, i2), 2, jf(:, i1), p + 1, t2)
        src%wy(ic, :, ib) = t1 - t2
      end do
    end do

    ! Remainder rule: collapsed Gauss n x n on the reference triangle.
    n = min(max(nrem, 1), pm_cnear_rem_max)
    call pm_gauss_1d(n, g, gw, st)
    src%nr = n*n
    q = 0
    do i = 1, n
      do j = 1, n
        q = q + 1
        u = g(i)
        v = g(j)*(1 - u)
        src%ur(:, q) = [u, v]
        src%wr(q) = gw(i)*gw(j)*(1 - u)
        src%yr(:, q) = c(:, 1) + u*(c(:, 2) + u*c(:, 4) + v*c(:, 5)) + &
             v*(c(:, 3) + v*c(:, 6))
        do a = 0, wmax
          do b = 0, wmax - a
            src%mv(mi(a, b), q) = u**a*v**b
          end do
        end do
      end do
    end do

    ! Degrees of M^d_ab: own need of each term, then M^(d+2) two degrees lower, eq.
    ! (5.13).
    src%lo = gmax + 1
    src%hi = -1
    do i = 1, merge(nterm, nterm_g, grad)
      d = (td(i) + 11)/2
      deg = 3*ti(i) + 4*tl(i)
      src%lo(d) = min(src%lo(d), deg)
      src%hi(d) = max(src%hi(d), deg + merge(p + 1, p + 3, i.le.nterm_g))
    end do
    do d = 0, nd - 1
      if (src%hi(d).lt.2) cycle
      src%hi(d + 1) = max(src%hi(d + 1), src%hi(d) - 2)
      src%lo(d + 1) = min(src%lo(d + 1), max(src%lo(d) - 2, 0))
    end do

! Finished
    return
  end subroutine pm_cnear_setup


!=========================================================================================
! Static moments md(a, b, id) = M^d_ab = int s1^a s2^b (w^2 + |s|^2)^(d/2) ds over the
! triangle pv (2, 3), d = 2 id - 11, for lo(id) <= a + b <= hi(id); origin at the foot of
! the point, height w >= 0.  M^d_00 only for d >= -3 (handbook eqs. 5.12, 5.13, 12.14).

  pure subroutine pm_cnear_static(pv, w, lo, hi, md)
    implicit none

! Parameters
    real(dp), intent(in) :: pv(2, 3)
    real(dp), value :: w
    integer, intent(in) :: lo(0:nd), hi(0:nd)
    real(dp), intent(out) :: md(0:gmax, 0:gmax, 0:nd)

! Local variables
    real(dp) :: s1(0:gmax, 0:gmax, 0:nj), s2(0:gmax, 0:nj), ps(0:nj)
    real(dp) :: jt(0:gmax, 0:nj), pp(-13:13), pq(-13:13), ba(0:gmax), bb(0:gmax)
    real(dp) :: cen(2), a(2), b(2), t(2), mo(2), p, sm, sp, r2, rm, rp, f1, f2, e, len
    real(dp) :: near, far, an, af, in2, if2, ck, tot, r(3, 3), rn(3), num, den, om
    integer :: glo(0:nj), ghi(0:nj), gtop, l, lb, d, jd, c, k, ia, ib, g, id

    w = max(w, w_min)
    ! Degrees of the edge sums at d: one below those of M^(d-2).
    gtop = -1
    do jd = 0, nj
      id = jd
      ghi(jd) = -1
      glo(jd) = 0
      if (id.le.nd) then
        ghi(jd) = hi(id) - 1
        glo(jd) = max(lo(id) - 1, 0)
      end if
      gtop = max(gtop, ghi(jd))
    end do
    s1 = 0
    s2 = 0
    ps = 0
    cen = sum(pv, 2)/3
    do l = 1, 3
      lb = mod(l, 3) + 1
      a = pv(:, l)
      b = pv(:, lb)
      len = norm2(b - a)
      t = (b - a)/len
      mo = [t(2), -t(1)]
      if (dot_product(mo, cen - a).gt.0) mo = -mo
      p = dot_product(mo, a)
      sm = dot_product(t, a)
      sp = dot_product(t, b)
      r2 = p*p + w*w
      rm = sqrt(r2 + sm*sm)
      rp = sqrt(r2 + sp*sp)
      f1 = p*mo(1)
      f2 = p*mo(2)
      ! Odd powers of the end distances.
      pp(1) = rp
      pq(1) = rm
      pp(-1) = 1/rp
      pq(-1) = 1/rm
      do d = 3, 13, 2
        pp(d) = pp(d - 2)*rp*rp
        pq(d) = pq(d - 2)*rm*rm
        pp(-d) = pp(2 - d)*pp(-1)*pp(-1)
        pq(-d) = pq(2 - d)*pq(-1)*pq(-1)
      end do
      ! J^d_0: logarithm at d = -1 (form without cancellation), up by (5.9), down by
      ! (12.14): series if the foot is off the edge and r is small, else recurrence.
      jt(0, 4) = pm_flog(merge((sp + rp)/max(sm + rm, tiny(1.0_dp)), &
           merge((rm - sm)/max(rp - sp, tiny(1.0_dp)), &
           (sp + rp)*(rm - sm)/max(r2, tiny(1.0_dp)), sp.le.0.0_dp), sm.ge.0.0_dp))
      do jd = 5, nj
        d = 2*jd - 9
        jt(0, jd) = (sp*pp(d) - sm*pq(d) + d*r2*jt(0, jd - 1))/(d + 1)
      end do
      near = min(abs(sm), abs(sp))
      far = max(abs(sm), abs(sp))
      if (sm*sp.gt.0 .and. r2.lt.series_u*(r2 + near*near)) then
        in2 = 1/(r2 + near*near)
        if2 = 1/(r2 + far*far)
        do jd = 3, 0, -1
          c = 8 - 2*jd
          an = sqrt(in2)**c
          af = sqrt(if2)**c
          ck = 1
          tot = 0
          do k = 0, series_terms - 1
            tot = tot + ck*(an - af)/(c + 2*k)
            ck = ck*r2*(2*k + 1)/(2*k + 2)
            an = an*in2
            af = af*if2
          end do
          jt(0, jd) = tot
        end do
      else
        do jd = 3, 0, -1
          d = 2*jd - 9
          jt(0, jd) = ((d + 3)*jt(0, jd + 1) - (sp*pp(d + 2) - sm*pq(d + 2)))/ &
               ((d + 2)*max(r2, tiny(1.0_dp)))
        end do
      end if
      ! J^d_1, then J^d_c = J^(d+2)_(c-2) - r^2 J^d_(c-2).
      do jd = 0, nj
        d = 2*jd - 9
        jt(1, jd) = (pp(d + 2) - pq(d + 2))/(d + 2)
      end do
      do c = 2, gtop
        do jd = 0, nj - c/2
          jt(c, jd) = jt(c - 2, jd + 1) - r2*jt(c - 2, jd)
        end do
      end do
      do jd = 0, nj
        ps(jd) = ps(jd) + p*jt(0, jd)
      end do
      ! Edge sums of s1^a s2^b R^d: coefficients bb of (f1 + t1 s)^a (f2 + t2 s)^b.
      ba = 0
      ba(0) = 1
      do ia = 0, gtop
        if (ia.gt.0) then
          do c = ia, 1, -1
            ba(c) = f1*ba(c) + t(1)*ba(c - 1)
          end do
          ba(0) = f1*ba(0)
        end if
        bb = ba
        do ib = 0, gtop - ia
          g = ia + ib
          if (ib.gt.0) then
            do c = g, 1, -1
              bb(c) = f2*bb(c) + t(2)*bb(c - 1)
            end do
            bb(0) = f2*bb(0)
          end if
          do jd = 0, nj
            if (g.lt.glo(jd) .or. g.gt.ghi(jd)) cycle
            e = dot_product(bb(0:g), jt(0:g, jd))
            s1(ia, ib, jd) = s1(ia, ib, jd) + mo(1)*e
            if (ia.eq.0) s2(ib, jd) = s2(ib, jd) + mo(2)*e
          end do
        end do
      end do
    end do

    ! Solid angle (magnitude), eq. (5.14).
    do l = 1, 3
      r(:, l) = [pv(1, l), pv(2, l), -w]
      rn(l) = norm2(r(:, l))
    end do
    num = abs(dot_product(r(:, 1), cross3(r(:, 2), r(:, 3))))
    den = rn(1)*rn(2)*rn(3) + dot_product(r(:, 1), r(:, 2))*rn(3) + &
         dot_product(r(:, 1), r(:, 3))*rn(2) + dot_product(r(:, 2), r(:, 3))*rn(1)
    om = 2*pm_fatan2(num, den)

    ! M^d_00 = omega/w at d = -3, then up; other moments down in d by (5.13).
    md = 0
    md(0, 0, 4) = om/w
    md(0, 0, 5) = ps(4) - w*om
    do id = 6, nd
      d = 2*id - 11
      md(0, 0, id) = (ps(id - 1) + d*w*w*md(0, 0, id - 1))/(d + 2)
    end do
    do id = nd - 1, 0, -1
      d = 2*id - 11
      do g = max(lo(id), 1), hi(id)
        do ia = 0, g
          ib = g - ia
          if (ia.ge.1) then
            e = s1(ia - 1, ib, id)
            if (ia.ge.2) e = e - (ia - 1)*md(ia - 2, ib, id + 1)
          else
            e = s2(ib - 1, id)
            if (ib.ge.2) e = e - (ib - 1)*md(0, ib - 2, id + 1)
          end if
          md(ia, ib, id) = e/(d + 2)
        end do
      end do
    end do

! Finished
    return
  end subroutine pm_cnear_static


!=========================================================================================
! c = a b for binary forms: a(j), b(j) multiply s1^(deg - j) s2^j.

  pure subroutine fmul(a, da, b, db, c)
    implicit none

! Parameters
    real(dp), intent(in) :: a(0:fmax), b(0:fmax)
    integer, value :: da, db
    real(dp), intent(out) :: c(0:fmax)

! Local variables
    integer :: i

    c = 0
    do i = 0, da
      c(i:i + db) = c(i:i + db) + a(i)*b(0:db)
    end do

! Finished
    return
  end subroutine fmul


!=========================================================================================
! Potentials of the nbf functions of src at x, eq. (12.17): a (3, nbf) = int g f dS, phi
! (nbf) = int g div f dS, and with src%grad dphi (3, nbf) = grad phi, cc (3, nbf) = curl
! a.  ok false: the metric with the curvature term is not positive definite at x (too
! far for the curvature).

  pure subroutine pm_cnear_potentials(src, x, a, phi, dphi, cc, ok)
    implicit none

! Parameters
    type(pm_cnear_src), intent(in) :: src
    real(dp), intent(in) :: x(3)
    complex(dp), intent(out) :: a(:, :), phi(:), dphi(:, :), cc(:, :)
    logical, intent(out) :: ok

! Local variables
    real(dp) :: u(2), y(3), j1(3), j2(3), d0(3), g11, g12, g22, b1, b2, det, w2
    real(dp) :: l11, l21, l22, al, be, ga, c3(0:3), pv(2, 3), rr(2)
    real(dp) :: md(0:gmax, 0:gmax, 0:nd), hf(0:fmax, nform), r1(0:fmax, 0:4)
    real(dp) :: t(0:fmax), ab(nm, ngroup), cm(nm, nm), pmr(nm, ngroup), e
    real(dp) :: r(nrm), er(nrm), ei(nrm), s1, s2, r0, i1, i2, c3v, c4v, tv(ngroup)
    real(dp) :: p3(0:4), p4(0:2), ipw(-11:1), dv(3)
    complex(dp) :: pm(nm), qm(nm), fac(ngroup), ek, vg, vd, ik, f(3), fd, yf(3), yd(3)
    real(dp), parameter :: corner(2, 3) = reshape([0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, &
         0.0_dp, 1.0_dp], [2, 3])
    integer :: it, i, j, l, q, ia, ib, id, deg, n, grp, m, ngr, nt, nw, dw

    ok = .false.
    ik = cmplx(0.0_dp, 1.0_dp, dp)*src%k
    ! Nearest point: flat projection, then Newton steps, eq. (12.7); centred frame.
    dv = x - src%c(:, 1)
    b1 = dot_product(src%e(:, 1), dv)
    b2 = dot_product(src%e(:, 2), dv)
    u = [src%gi(1)*b1 + src%gi(2)*b2, src%gi(2)*b1 + src%gi(3)*b2]
    do it = 0, newton
      y = src%c(:, 1) + u(1)*(src%c(:, 2) + u(1)*src%c(:, 4) + u(2)*src%c(:, 5)) + &
           u(2)*(src%c(:, 3) + u(2)*src%c(:, 6))
      j1 = src%c(:, 2) + 2*u(1)*src%c(:, 4) + u(2)*src%c(:, 5)
      j2 = src%c(:, 3) + u(1)*src%c(:, 5) + 2*u(2)*src%c(:, 6)
      d0 = y - x
      g11 = dot_product(j1, j1) + dot_product(d0, src%h(:, 1))
      g12 = dot_product(j1, j2) + dot_product(d0, src%h(:, 2))
      g22 = dot_product(j2, j2) + dot_product(d0, src%h(:, 3))
      det = g11*g22 - g12*g12
      if (.not.(g11.gt.0 .and. det.gt.0)) return
      if (it.lt.newton) then
        b1 = dot_product(j1, d0)
        b2 = dot_product(j2, d0)
        u = u - [g22*b1 - g12*b2, g11*b2 - g12*b1]/det
      end if
    end do
    ok = .true.
    w2 = dot_product(d0, d0)
    ! Cholesky factor, eq. (12.12): s = L^T rho; rho1 = al s1 + be s2, rho2 = ga s2.
    l11 = sqrt(g11)
    l21 = g12/l11
    l22 = sqrt(g22 - l21*l21)
    al = 1/l11
    be = -l21/(l11*l22)
    ga = 1/l22
    ! Image triangle T*.
    do l = 1, 3
      rr = corner(:, l) - u
      pv(:, l) = [l11*rr(1) + l21*rr(2), l22*rr(2)]
    end do
    call pm_cnear_static(pv, sqrt(w2), src%lo, src%hi, md)

    ! Forms c3^i c4^l in s.  r1(:, n) = rho1^n.
    c3 = [dot_product(j1, src%h(:, 1)), 2*dot_product(j1, src%h(:, 2)) + &
         dot_product(j2, src%h(:, 1)), dot_product(j1, src%h(:, 3)) + &
         2*dot_product(j2, src%h(:, 2)), dot_product(j2, src%h(:, 3))]
    r1 = 0
    r1(0, 0) = 1
    do n = 1, 4
      r1(0, n) = al*r1(0, n - 1)
      do j = 1, n
        r1(j, n) = al*r1(j, n - 1) + be*r1(j - 1, n - 1)
      end do
    end do
    hf = 0
    hf(0, 1) = 1
    do j = 0, 3
      hf(j:3, 2) = hf(j:3, 2) + c3(j)*ga**j*r1(0:3 - j, 3 - j)
    end do
    do j = 0, 4
      hf(j:4, 6) = hf(j:4, 6) + src%c4(j)*ga**j*r1(0:4 - j, 4 - j)
    end do
    call fmul(hf(:, 2), 3, hf(:, 2), 3, hf(:, 3))
    call fmul(hf(:, 3), 6, hf(:, 2), 3, hf(:, 4))
    call fmul(hf(:, 2), 3, hf(:, 6), 4, hf(:, 8))
    if (src%grad) then
      call fmul(hf(:, 4), 9, hf(:, 2), 3, hf(:, 5))
      call fmul(hf(:, 6), 4, hf(:, 6), 4, hf(:, 7))
      call fmul(hf(:, 3), 6, hf(:, 6), 4, hf(:, 9))
    end if

    ! Add-back, eq. (12.13): ab(m, group) = int s1^a s2^b T ds / det L.
    ngr = merge(ngroup, 2, src%grad)
    nt = merge(nterm, nterm_g, src%grad)
    ab = 0
    do i = 1, nt
      grp = tg(i)
      id = (td(i) + 11)/2
      deg = 3*ti(i) + 4*tl(i)
      t = tc(i)*hf(:, fid(ti(i), tl(i)))
      dw = merge(src%p + 1, src%p + 3, grp.le.2)
      do ia = 0, dw
        do ib = 0, dw - ia
          e = 0
          do j = 0, deg
            e = e + t(j)*md(ia + deg - j, ib + j, id)
          end do
          ab(mi(ia, ib), grp) = ab(mi(ia, ib), grp) + e
        end do
      end do
    end do
    ! Monomials u^i v^j = (u0 + rho(s))^(i, j) in s: rows of cm.
    nw = merge(src%n3, src%n1, src%grad)
    dw = merge(src%p + 3, src%p + 1, src%grad)
    cm(1:nw, 1:nw) = 0
    cm(1, 1) = 1
    do deg = 1, dw
      do j = 0, deg
        i = deg - j
        m = mi(i, j)
        if (i.ge.1) then
          q = mi(i - 1, j)
          cm(m, 1:nw) = u(1)*cm(q, 1:nw)
          do ia = 0, deg - 1
            do ib = 0, deg - 1 - ia
              e = cm(q, mi(ia, ib))
              cm(m, mi(ia + 1, ib)) = cm(m, mi(ia + 1, ib)) + al*e
              cm(m, mi(ia, ib + 1)) = cm(m, mi(ia, ib + 1)) + be*e
            end do
          end do
        else
          q = mi(0, j - 1)
          cm(m, 1:nw) = u(2)*cm(q, 1:nw)
          do ia = 0, deg - 1
            do ib = 0, deg - 1 - ia
              cm(m, mi(ia, ib + 1)) = cm(m, mi(ia, ib + 1)) + ga*cm(q, mi(ia, ib))
            end do
          end do
        end if
      end do
    end do
    det = l11*l22
    do grp = 1, ngr
      n = merge(src%n1, src%n3, grp.le.2)
      do m = 1, n
        pmr(m, grp) = dot_product(cm(m, 1:n), ab(1:n, grp))/det
      end do
    end do
    fac = [cmplx(1.0_dp, 0.0_dp, dp), -src%k**2/2, cmplx(-1.0_dp, 0.0_dp, dp), &
         -src%k**2/2, src%k**4/8]
    pm(1:src%n1) = pmr(1:src%n1, 1) + fac(2)*pmr(1:src%n1, 2)
    if (src%grad) qm(1:src%n3) = fac(3)*pmr(1:src%n3, 3) + fac(4)*pmr(1:src%n3, 4) + &
         fac(5)*pmr(1:src%n3, 5)

    ! Remainder (kernel - T) on the fixed rule, eq. (12.15).
    do q = 1, src%nr
      r(q) = sqrt((src%yr(1, q) - x(1))**2 + (src%yr(2, q) - x(2))**2 + &
           (src%yr(3, q) - x(3))**2)
    end do
    call pm_eik(src%k, r, src%nr, er, ei)
    do q = 1, src%nr
      rr = src%ur(:, q) - u
      s1 = l11*rr(1) + l21*rr(2)
      s2 = l22*rr(2)
      r0 = sqrt(w2 + s1*s1 + s2*s2)
      c3v = rr(1)*(rr(1)*(c3(0)*rr(1) + c3(1)*rr(2)) + c3(2)*rr(2)*rr(2)) + &
           c3(3)*rr(2)**3
      c4v = rr(1)*(rr(1)*(rr(1)*(src%c4(0)*rr(1) + src%c4(1)*rr(2)) + &
           src%c4(2)*rr(2)*rr(2)) + src%c4(3)*rr(2)**3) + src%c4(4)*rr(2)**4
      p3(0) = 1
      do i = 1, 4
        p3(i) = p3(i - 1)*c3v
      end do
      p4 = [1.0_dp, c4v, c4v*c4v]
      i1 = 1/r0
      i2 = i1*i1
      ipw(1) = r0
      ipw(-1) = i1
      do i = -3, -11, -2
        ipw(i) = ipw(i + 2)*i2
      end do
      tv = 0
      do i = 1, nt
        tv(tg(i)) = tv(tg(i)) + tc(i)*p3(ti(i))*p4(tl(i))*ipw(td(i))
      end do
      ek = cmplx(er(q), ei(q), dp)/r(q)
      vg = src%wr(q)*(ek - tv(1) - fac(2)*tv(2))
      pm(1:src%n1) = pm(1:src%n1) + vg*src%mv(1:src%n1, q)
      if (src%grad) then
        vd = src%wr(q)*((ik*r(q) - 1)*ek/r(q)**2 - fac(3)*tv(3) - fac(4)*tv(4) - &
             fac(5)*tv(5))
        qm(1:src%n3) = qm(1:src%n3) + vd*src%mv(1:src%n3, q)
      end if
    end do

    ! Potentials of the functions; grad g = -kappa D, D = y - x, eq. (12.18).
    do ib = 1, src%nbf
      do i = 1, 3
        a(i, ib) = sum(pm(1:src%n1)*src%wf(i, 1:src%n1, ib))/pi4
      end do
      phi(ib) = sum(pm(1:src%n1)*src%wf(4, 1:src%n1, ib))/pi4
      if (src%grad) then
        do i = 1, 3
          f(i) = sum(qm(1:src%n1)*src%wf(i, 1:src%n1, ib))
          yf(i) = sum(qm(1:src%n3)*src%wy(i, 1:src%n3, ib))
          yd(i) = sum(qm(1:src%n3)*src%wy(3 + i, 1:src%n3, ib))
        end do
        fd = sum(qm(1:src%n1)*src%wf(4, 1:src%n1, ib))
        dphi(:, ib) = -(yd - x*fd)/pi4
        cc(1, ib) = -(yf(1) - (x(2)*f(3) - x(3)*f(2)))/pi4
        cc(2, ib) = -(yf(2) - (x(3)*f(1) - x(1)*f(3)))/pi4
        cc(3, ib) = -(yf(3) - (x(1)*f(2) - x(2)*f(1)))/pi4
      end if
    end do

! Finished
    return
  end subroutine pm_cnear_potentials

end module pm_cnear
