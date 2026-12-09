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
  public :: pm_cnear_monomials
  public :: pm_crot_weights
  public :: pm_cnear_static
  public :: pm_cnear_rem_max
  public :: pm_cnear_gmax, pm_cnear_nd

! Constant definitions
! Weight degrees p + 1 (g) and p + 3 (g'/R); monomials u^a v^b, index (a + b)(a + b + 1)/2
! + b + 1.  Rotated source (n x f), eq. (12.22): Taylor weights about u0, factor
! 1 / |j1 x j2| to degree rot_t; degrees p + 3 + rot_t (g) and p + 5 + rot_t (g'/R).
  integer, parameter :: wmax = 6
  integer, parameter :: nmp = (wmax + 1)*(wmax + 2)/2
  integer, parameter :: rot_t = 3
  integer, parameter :: rot_d = 3 + rot_t
  integer, parameter :: wtop = 8 + rot_t
  integer, parameter :: nm = (wtop + 1)*(wtop + 2)/2
  integer, parameter :: mf = pm_max_shapes
! Monomial index mi (a, b) of u^a v^b: degree blocks, b rising in a block.
  integer, private :: i0, j0
  integer, parameter :: mi(-1:wtop, -1:wtop) = reshape([(((i0 + j0)*(i0 + j0 + 1)/2 + &
       j0 + 1, i0 = -1, wtop), j0 = -1, wtop)], [wtop + 2, wtop + 2])
! Binomial coefficients of (1 + x)^(-1/2).
  real(dp), parameter :: bin(0:4) = [1.0_dp, -0.5_dp, 0.375_dp, -0.3125_dp, &
       0.2734375_dp]
! Remainder rule: at most pm_cnear_rem_max points per dimension.
  integer, parameter :: pm_cnear_rem_max = 32
  integer, parameter :: nrm = pm_cnear_rem_max**2
! Static moments M^d_ab: d = 2 id - 11, id = 0 .. nd; a + b <= gmax.
  integer, parameter :: pm_cnear_nd = 12
  integer, parameter :: pm_cnear_gmax = 12 + wtop
  integer, parameter :: nd = pm_cnear_nd, gmax = pm_cnear_gmax
! Edge integrals J^d_c: d = 2 jd - 9, jd = 0 .. njj; lanes of the edge sums: jd = 0 .. nj.
  integer, parameter :: nj = 11
  integer, parameter :: njj = 12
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
! Weight degrees dg, dk with n1, n3 monomials.  rot: source n x f; fm (lane, m, 1:2) =
! monomial coefficients of fh; bx (lane, 4, nr) = n x J fh, div_s at ur (lanes of
! functions).
  type pm_cnear_src
    integer :: p = 0, nbf = 0, nr = 0, n1 = 0, n3 = 0, dg = 0, dk = 0
    logical :: grad = .false., rot = .false.
    complex(dp) :: k
    real(dp) :: c(3, 6), e(3, 2), gi(3), h(3, 3), c4(0:4)
    real(dp) :: wf(4, nmp, pm_max_bf), wy(6, nmp, pm_max_bf), fm(pm_max_bf, mf, 2)
    real(dp) :: ur(2, nrm), wr(nrm), yr(3, nrm), mv(nmp, nrm)
    real(dp), allocatable :: bx(:, :, :)
    integer :: lo(0:nd), hi(0:nd)
  end type pm_cnear_src

contains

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
! nrem, grad: gradient kernel wanted, rot: source n x f (dh not used).

  pure subroutine pm_cnear_setup(c, p, nbf, fh, dh, k, nrem, grad, rot, src)
    implicit none

! Parameters
    real(dp), intent(in) :: c(3, 6)
    integer, value :: p, nbf
    real(dp), intent(in) :: fh(:, :, :), dh(:, :)
    complex(dp), value :: k
    integer, value :: nrem
    logical, value :: grad, rot
    type(pm_cnear_src), intent(out) :: src

! Local variables
    integer, parameter :: ms = pm_max_shapes
    real(dp) :: g(pm_gauss_max_n), gw(pm_gauss_max_n), vm(ms, 2*ms)
    real(dp) :: j1(nm, 3), j2(nm, 3), yy(nm, 3), f1(nm), f2(nm), fd(nm), jf(nm, 3)
    real(dp) :: t1(nm), t2(nm), a11, a12, a22, det, u, v
    integer :: m, i, j, q, a, b, ib, ic, i1, i2, st, n, d, deg

    src%p = p
    src%nbf = nbf
    src%k = k
    src%grad = grad
    src%rot = rot
    src%c = c
    src%dg = p + merge(rot_d, 1, rot)
    src%dk = src%dg + 2
    src%n1 = (src%dg + 1)*(src%dg + 2)/2
    src%n3 = (src%dk + 1)*(src%dk + 2)/2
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

    m = (p + 1)*(p + 2)/2
    call node_inverse(p, vm)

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
        if (.not.rot) fd(i) = dot_product(vm(i, m + 1:2*m), dh(1:m, ib))
      end do
      src%fm(ib, 1:m, 1) = f1(1:m)
      src%fm(ib, 1:m, 2) = f2(1:m)
      if (rot) cycle
      do ic = 1, 3
        call pmul(j1(:, ic), 1, f1, p, t1)
        call pmul(j2(:, ic), 1, f2, p, t2)
        jf(:, ic) = t1 + t2
        src%wf(ic, :, ib) = jf(1:nmp, ic)
        call pmul(yy(:, ic), 2, fd, p, t1)
        src%wy(3 + ic, :, ib) = t1(1:nmp)
      end do
      src%wf(4, :, ib) = fd(1:nmp)
      do ic = 1, 3
        i1 = mod(ic, 3) + 1
        i2 = mod(ic + 1, 3) + 1
        call pmul(yy(:, i1), 2, jf(:, i2), p + 1, t1)
        call pmul(yy(:, i2), 2, jf(:, i1), p + 1, t2)
        src%wy(ic, :, ib) = t1(1:nmp) - t2(1:nmp)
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
    ! Rotated source: exact weights at the rule points, lanes of 4 functions.
    if (rot) then
      n = 4*((nbf + 3)/4)
      src%fm(nbf + 1:n, 1:m, :) = 0
      allocate (src%bx(n, 4, src%nr))
      do q = 1, src%nr
        call pm_crot_weights(c, p, n, src%fm, src%ur(:, q), src%bx(:, :, q))
      end do
    end if

    ! Degrees of M^d_ab: own need of each term, then M^(d+2) two degrees lower, eq.
    ! (5.13).
    src%lo = gmax + 1
    src%hi = -1
    do i = 1, merge(nterm, nterm_g, grad)
      d = (td(i) + 11)/2
      deg = 3*ti(i) + 4*tl(i)
      src%lo(d) = min(src%lo(d), deg)
      src%hi(d) = max(src%hi(d), deg + merge(src%dg, src%dk, i.le.nterm_g))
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
! Inverse of the node matrix of degree p in vm (:, m + 1:2 m): monomial coefficients from
! values at the Lagrange nodes (Gauss-Jordan, pivots).

  pure subroutine node_inverse(p, vm)
    implicit none

! Parameters
    integer, value :: p
    real(dp), intent(out) :: vm(mf, 2*mf)

! Local variables
    real(dp) :: row(2*mf), piv, f, u, v
    integer :: abc(3, mf), m, i, j, q, a, b, st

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
      row(1:2*m) = vm(i, 1:2*m)
      vm(i, 1:2*m) = vm(q, 1:2*m)
      vm(q, 1:2*m) = row(1:2*m)
      piv = 1/vm(i, i)
      vm(i, 1:2*m) = piv*vm(i, 1:2*m)
      do j = 1, m
        if (j.eq.i) cycle
        f = vm(j, i)
        vm(j, 1:2*m) = vm(j, 1:2*m) - f*vm(i, 1:2*m)
      end do
    end do

! Finished
    return
  end subroutine node_inverse


!=========================================================================================
! Monomial coefficients fm (lane, m, 1:2) of the reference tables fh (2, m, nbf); lanes
! above nbf zero.

  pure subroutine pm_cnear_monomials(p, nbf, fh, fm)
    implicit none

! Parameters
    integer, value :: p, nbf
    real(dp), intent(in) :: fh(:, :, :)
    real(dp), intent(out) :: fm(:, :, :)

! Local variables
    real(dp) :: vm(mf, 2*mf)
    integer :: m, i, ib

    m = (p + 1)*(p + 2)/2
    call node_inverse(p, vm)
    fm = 0
    do ib = 1, nbf
      do i = 1, m
        fm(ib, i, 1) = dot_product(vm(i, m + 1:2*m), fh(1, 1:m, ib))
        fm(ib, i, 2) = dot_product(vm(i, m + 1:2*m), fh(2, 1:m, ib))
      end do
    end do

! Finished
    return
  end subroutine pm_cnear_monomials


!=========================================================================================
! Rotated weights at the reference point u, eq. (12.21), of the functions in lanes 1 to
! nv: w (a, 1:3) = n x J fh_a |j1 x j2| and w (a, 4) = div_s (n x f_a) |j1 x j2|; map c,
! monomial coefficients fm (lane, m, 1:2).

  pure subroutine pm_crot_weights(c, p, nv, fm, u, w)
    implicit none

! Parameters
    real(dp), intent(in) :: c(3, 6), fm(:, :, :), u(2)
    integer, value :: p, nv
    real(dp), intent(out) :: w(:, :)

! Local variables
    real(dp) :: mo(mf), m1(mf), m2(mf), pu(-1:3), pv(-1:3), j1(3), j2(3), h(3, 3)
    real(dp) :: g11, g12, g22, det, jd, q1(3), q2(3), d11(2), d12(2), d22(2), dd(2)
    real(dp) :: f(pm_max_bf, 2), fu(pm_max_bf, 2), fv(pm_max_bf, 2), c1, c2, e1, e2
    integer :: a, b, i, m

    m = (p + 1)*(p + 2)/2
    pu(-1) = 0
    pv(-1) = 0
    pu(0) = 1
    pv(0) = 1
    do a = 1, p
      pu(a) = pu(a - 1)*u(1)
      pv(a) = pv(a - 1)*u(2)
    end do
    do a = 0, p
      do b = 0, p - a
        i = mi(a, b)
        mo(i) = pu(a)*pv(b)
        m1(i) = a*pu(a - 1)*pv(b)
        m2(i) = b*pu(a)*pv(b - 1)
      end do
    end do
    j1 = c(:, 2) + 2*u(1)*c(:, 4) + u(2)*c(:, 5)
    j2 = c(:, 3) + u(1)*c(:, 5) + 2*u(2)*c(:, 6)
    h(:, 1) = 2*c(:, 4)
    h(:, 2) = c(:, 5)
    h(:, 3) = 2*c(:, 6)
    g11 = dot_product(j1, j1)
    g12 = dot_product(j1, j2)
    g22 = dot_product(j2, j2)
    det = g11*g22 - g12*g12
    jd = sqrt(det)
    q1 = (g11*j2 - g12*j1)/jd
    q2 = (g12*j2 - g22*j1)/jd
    ! Derivatives of the metric and of its determinant.
    d11 = 2*[dot_product(j1, h(:, 1)), dot_product(j1, h(:, 2))]
    d12 = [dot_product(h(:, 1), j2) + dot_product(j1, h(:, 2)), &
         dot_product(h(:, 2), j2) + dot_product(j1, h(:, 3))]
    d22 = 2*[dot_product(j2, h(:, 2)), dot_product(j2, h(:, 3))]
    dd = d11*g22 + g11*d22 - 2*g12*d12
    ! fh and its derivatives, lanes of functions.
    f(1:nv, :) = 0
    fu(1:nv, :) = 0
    fv(1:nv, :) = 0
    do b = 1, 2
      do i = 1, m
        f(1:nv, b) = f(1:nv, b) + mo(i)*fm(1:nv, i, b)
        fu(1:nv, b) = fu(1:nv, b) + m1(i)*fm(1:nv, i, b)
        fv(1:nv, b) = fv(1:nv, b) + m2(i)*fm(1:nv, i, b)
      end do
    end do
    do i = 1, 3
      w(1:nv, i) = f(1:nv, 1)*q1(i) + f(1:nv, 2)*q2(i)
    end do
    ! Covariant components n_c = g_c1 f1 + g_c2 f2; div = -(d1 (n2 / jd) - d2 (n1 / jd)):
    ! -(d1 n2 - d2 n1) / jd + (n2 dd1 - n1 dd2) / (2 jd det).
    c1 = (d11(2) - d12(1))/jd + (g12*dd(1) - g11*dd(2))/(2*jd*det)
    c2 = (d12(2) - d22(1))/jd + (g22*dd(1) - g12*dd(2))/(2*jd*det)
    e1 = g12/jd
    e2 = g22/jd
    w(1:nv, 4) = c1*f(1:nv, 1) + c2*f(1:nv, 2) - e1*fu(1:nv, 1) - e2*fu(1:nv, 2) + &
         (g11/jd)*fv(1:nv, 1) + e1*fv(1:nv, 2)

! Finished
    return
  end subroutine pm_crot_weights


!=========================================================================================
! c = c + s a b for polynomials as monomial vectors, degrees da, db; terms above degree
! cap dropped.

  pure subroutine pacc(a, da, b, db, cap, s, c)
    implicit none

! Parameters
    real(dp), intent(in) :: a(:), b(:)
    integer, value :: da, db, cap
    real(dp), value :: s
    real(dp), intent(inout) :: c(:)

! Local variables
    real(dp) :: e
    integer :: a1, a2, d, i, j

    ! Degree block d of b: contiguous in b and in c.
    do a1 = 0, da
      do a2 = 0, da - a1
        e = s*a(mi(a1, a2))
        do d = 0, min(db, cap - a1 - a2)
          i = mi(a1 + d, a2)
          j = mi(d, 0)
          c(i:i + d) = c(i:i + d) + e*b(j:j + d)
        end do
      end do
    end do

! Finished
    return
  end subroutine pacc


!=========================================================================================
! t (f) = t (f) + s sum_m pl (m) mo (f + m): moments mo of the product of the polynomial
! pl (degree dl) and each monomial f of degree <= df.

  pure subroutine adj(pl, dl, mo, df, s, t)
    implicit none

! Parameters
    real(dp), intent(in) :: pl(:)
    complex(dp), intent(in) :: mo(:)
    integer, value :: dl, df
    real(dp), value :: s
    complex(dp), intent(inout) :: t(:)

! Local variables
    real(dp) :: er, ei
    integer :: b1, b2, d, i, j, l

    ! Degree block d of pl: contiguous in pl and in mo.
    do b1 = 0, df
      do b2 = 0, df - b1
        er = 0
        ei = 0
        do d = 0, dl
          i = mi(d, 0)
          j = mi(d + b1, b2)
          do l = 0, d
            er = er + pl(i + l)*real(mo(j + l))
            ei = ei + pl(i + l)*aimag(mo(j + l))
          end do
        end do
        t(mi(b1, b2)) = t(mi(b1, b2)) + s*cmplx(er, ei, dp)
      end do
    end do

! Finished
    return
  end subroutine adj


!=========================================================================================
! Static moments md(a, b, id) = M^d_ab = int s1^a s2^b (w^2 + |s|^2)^(d/2) ds over the
! triangle pv (2, 3), d = 2 id - 11, for lo(id) <= a + b <= hi(id); origin at the foot of
! the point, height w >= 0.  M^d_00 only for d >= -3 (handbook eqs. 5.12, 5.13, 12.14).
! Entries of md outside these degrees are not set.

  pure subroutine pm_cnear_static(pv, w, lo, hi, md)
    implicit none

! Parameters
    real(dp), intent(in) :: pv(2, 3)
    real(dp), value :: w
    integer, intent(in) :: lo(0:nd), hi(0:nd)
    real(dp), intent(inout) :: md(0:gmax, 0:gmax, 0:nd)

! Local variables
    real(dp) :: s1(0:nj, 0:gmax, 0:gmax), s2(0:nj, 0:gmax), ps(0:nj)
    real(dp) :: jtt(0:nj, 0:gmax), ec(0:nj, 0:gmax), ep(0:nj, 0:gmax)
    real(dp) :: fs, ts, qa, qp
    logical :: xd
    real(dp) :: jt(0:gmax, 0:njj), pp(-13:17), pq(-13:17), ba(0:gmax)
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
      do d = 15, 17, 2
        pp(d) = pp(d - 2)*rp*rp
        pq(d) = pq(d - 2)*rm*rm
      end do
      jt = 0
      ! J^d_0: logarithm at d = -1 (form without cancellation), up by (5.9), down by
      ! (12.14): series if the foot is off the edge and r is small, else recurrence.
      jt(0, 4) = pm_flog(merge((sp + rp)/max(sm + rm, tiny(1.0_dp)), &
           merge((rm - sm)/max(rp - sp, tiny(1.0_dp)), &
           (sp + rp)*(rm - sm)/max(r2, tiny(1.0_dp)), sp.le.0.0_dp), sm.ge.0.0_dp))
      do jd = 5, njj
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
      do jd = 0, njj
        d = 2*jd - 9
        jt(1, jd) = (pp(d + 2) - pq(d + 2))/(d + 2)
      end do
      do c = 2, gtop
        do jd = 0, njj - c/2
          jt(c, jd) = jt(c - 2, jd + 1) - r2*jt(c - 2, jd)
        end do
      end do
      do jd = 0, nj
        ps(jd) = ps(jd) + p*jt(0, jd)
      end do
      ! Edge sums E_ab = int s1^a s2^b R^d, all d in lanes.  Edge: m1 s1 + m2 s2 = p;
      ! per degree g one seed (pure power of the variable with the smaller |m|, from the
      ! coefficients ba of (f + t s)^g), then E (i + 1) = (p E_(g-1) (i) - m' E (i))/m.
      jtt(0:nj, 0:max(gtop, 0)) = transpose(jt(0:max(gtop, 0), 0:nj))
      xd = abs(mo(1)).ge.abs(mo(2))
      fs = merge(f2, f1, xd)
      ts = merge(t(2), t(1), xd)
      qa = merge(mo(2)/mo(1), mo(1)/mo(2), xd)
      qp = p/merge(mo(1), mo(2), xd)
      ba = 0
      ba(0) = 1
      do g = 0, gtop
        if (g.gt.0) then
          do c = g, 1, -1
            ba(c) = fs*ba(c) + ts*ba(c - 1)
          end do
          ba(0) = fs*ba(0)
        end if
        ec(:, 0) = 0
        do c = 0, g
          ec(:, 0) = ec(:, 0) + ba(c)*jtt(:, c)
        end do
        do c = 0, g - 1
          ec(:, c + 1) = qp*ep(:, c) - qa*ec(:, c)
        end do
        do c = 0, g
          ia = merge(c, g - c, xd)
          ib = g - ia
          if (l.eq.1) then
            s1(:, ia, ib) = mo(1)*ec(:, c)
            if (ia.eq.0) s2(:, ib) = mo(2)*ec(:, c)
          else
            s1(:, ia, ib) = s1(:, ia, ib) + mo(1)*ec(:, c)
            if (ia.eq.0) s2(:, ib) = s2(:, ib) + mo(2)*ec(:, c)
          end if
        end do
        ep(:, 0:g) = ec(:, 0:g)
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
            e = s1(id, ia - 1, ib)
            if (ia.ge.2) e = e - (ia - 1)*md(ia - 2, ib, id + 1)
          else
            e = s2(id, ib - 1)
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
! far for the curvature).  Rotated source: moments of the series against monomials of
! rho = u - u0, exact weights times the kernel on the rule, eq. (12.22).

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
    real(dp) :: r(nrm), er(nrm), ei(nrm), s1, s2, r0, i1, i2, c3v, c4v, tv(nrm, ngroup)
    real(dp) :: p3(nrm, 0:4), p4(nrm, 0:2), ip(nrm, 0:6), dv(3), vr, vi
    real(dp) :: pr(nm + 2), pi(nm + 2), qr(nm + 2), qi(nm + 2), mq(nm + 2)
    real(dp) :: xr(pm_max_bf, 10), xi(pm_max_bf, 10), gr, gi, kr(3), ki(3)
    complex(dp) :: pm(nm), qm(nm), fac(ngroup), vd, ik, f(3), fd, yf(3), yd(3), kap
    real(dp), parameter :: corner(2, 3) = reshape([0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, &
         0.0_dp, 1.0_dp], [2, 3])
    integer :: it, i, j, l, q, ia, ib, id, deg, n, grp, m, ngr, nt, nw, dw, nq, nv4
    logical :: cx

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
      dw = merge(src%dg, src%dk, grp.le.2)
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
    ! Monomials u^i v^j = (u0 + rho(s))^(i, j) in s: rows of cm.  Rotated source:
    ! monomials of rho.
    nw = merge(src%n3, src%n1, src%grad)
    dw = merge(src%dk, src%dg, src%grad)
    cm(1:nw, 1:nw) = 0
    cm(1, 1) = 1
    do deg = 1, dw
      ! Rotated source: the row of degree deg is a form of degree deg in s.
      n = merge(deg - 1, 0, src%rot)
      nt = mi(0, deg - 1)
      do j = 0, deg
        i = deg - j
        m = mi(i, j)
        if (i.ge.1) then
          q = mi(i - 1, j)
          if (.not.src%rot) cm(m, 1:nt) = u(1)*cm(q, 1:nt)
          do l = n, deg - 1
            do ib = 0, l
              e = cm(q, mi(l - ib, ib))
              cm(m, mi(l - ib + 1, ib)) = cm(m, mi(l - ib + 1, ib)) + al*e
              cm(m, mi(l - ib, ib + 1)) = cm(m, mi(l - ib, ib + 1)) + be*e
            end do
          end do
        else
          q = mi(0, j - 1)
          if (.not.src%rot) cm(m, 1:nt) = u(2)*cm(q, 1:nt)
          do l = n, deg - 1
            do ib = 0, l
              cm(m, mi(l - ib, ib + 1)) = cm(m, mi(l - ib, ib + 1)) + &
                   ga*cm(q, mi(l - ib, ib))
            end do
          end do
        end if
      end do
    end do
    det = l11*l22
    do grp = 1, ngr
      do deg = 0, merge(src%dg, src%dk, grp.le.2)
        i = merge(mi(deg, 0), 1, src%rot)
        j = mi(0, deg)
        do m = mi(deg, 0), j
          pmr(m, grp) = dot_product(cm(m, i:j), ab(i:j, grp))/det
        end do
      end do
    end do
    nt = merge(nterm, nterm_g, src%grad)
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
    ! Series terms of all rule points: lanes over the points.
    nq = src%nr
    do q = 1, nq
      s1 = src%ur(1, q) - u(1)
      s2 = src%ur(2, q) - u(2)
      c3v = s1*(s1*(c3(0)*s1 + c3(1)*s2) + c3(2)*s2*s2) + c3(3)*s2**3
      c4v = s1*(s1*(s1*(src%c4(0)*s1 + src%c4(1)*s2) + src%c4(2)*s2*s2) + &
           src%c4(3)*s2**3) + src%c4(4)*s2**4
      r0 = w2 + (l11*s1 + l21*s2)**2 + (l22*s2)**2
      i2 = 1/r0
      ip(q, 1) = sqrt(i2)
      ip(q, 0) = r0*ip(q, 1)
      ip(q, 2) = ip(q, 1)*i2
      ip(q, 3) = ip(q, 2)*i2
      ip(q, 4) = ip(q, 3)*i2
      ip(q, 5) = ip(q, 4)*i2
      ip(q, 6) = ip(q, 5)*i2
      p3(q, 0) = 1
      p3(q, 1) = c3v
      p3(q, 2) = c3v*c3v
      p3(q, 3) = p3(q, 2)*c3v
      p3(q, 4) = p3(q, 2)*p3(q, 2)
      p4(q, 0) = 1
      p4(q, 1) = c4v
      p4(q, 2) = c4v*c4v
    end do
    tv(1:nq, 1:ngr) = 0
    do i = 1, nt
      tv(1:nq, tg(i)) = tv(1:nq, tg(i)) + tc(i)*p3(1:nq, ti(i))*p4(1:nq, tl(i))* &
           ip(1:nq, (1 - td(i))/2)
    end do
    ! Remainder (kernel - T) on the fixed rule, eq. (12.15); monomials in lanes of 4.
    n = 4*((merge(src%n3, src%n1, src%grad) + 3)/4)
    m = 4*((src%n1 + 3)/4)
    cx = abs(aimag(src%k)).gt.0
    pr(1:n) = 0
    pi(1:n) = 0
    qr(1:n) = 0
    qi(1:n) = 0
    mq(1:n) = 0
    nv4 = 4*((src%nbf + 3)/4)
    xr(1:nv4, :) = 0
    xi(1:nv4, :) = 0
    do q = 1, nq
      i1 = 1/r(q)
      s1 = er(q)*i1
      s2 = ei(q)*i1
      if (src%rot) then
        ! Series against the monomials of rho; kernel against the exact weights.
        ! The imaginary parts of the series are zero for real k.
        rr = src%ur(:, q) - u
        mq(1) = 1
        do deg = 1, dw
          i = mi(deg, 0)
          j = mi(deg - 1, 0)
          mq(i:i + deg - 1) = rr(1)*mq(j:j + deg - 1)
          mq(i + deg) = rr(2)*mq(i - 1)
        end do
        vr = -src%wr(q)*(tv(q, 1) + real(fac(2))*tv(q, 2))
        pr(1:m) = pr(1:m) + vr*mq(1:m)
        if (cx) then
          vi = -src%wr(q)*aimag(fac(2))*tv(q, 2)
          pi(1:m) = pi(1:m) + vi*mq(1:m)
        end if
        gr = src%wr(q)*s1
        gi = src%wr(q)*s2
        do i = 1, 4
          xr(1:nv4, i) = xr(1:nv4, i) + gr*src%bx(1:nv4, i, q)
          xi(1:nv4, i) = xi(1:nv4, i) + gi*src%bx(1:nv4, i, q)
        end do
        if (src%grad) then
          vd = -src%wr(q)*(fac(3)*tv(q, 3) + fac(4)*tv(q, 4) + fac(5)*tv(q, 5))
          qr(1:n) = qr(1:n) + real(vd)*mq(1:n)
          if (cx) qi(1:n) = qi(1:n) + aimag(vd)*mq(1:n)
          kap = -(ik*r(q) - 1)*cmplx(gr, gi, dp)*i1*i1
          kr = real(kap)*(src%yr(:, q) - x)
          ki = aimag(kap)*(src%yr(:, q) - x)
          do i = 1, 3
            j = 1 + mod(i, 3)
            l = 1 + mod(j, 3)
            xr(1:nv4, 4 + i) = xr(1:nv4, 4 + i) + kr(i)*src%bx(1:nv4, 4, q)
            xi(1:nv4, 4 + i) = xi(1:nv4, 4 + i) + ki(i)*src%bx(1:nv4, 4, q)
            xr(1:nv4, 7 + i) = xr(1:nv4, 7 + i) + kr(j)*src%bx(1:nv4, l, q) - &
                 kr(l)*src%bx(1:nv4, j, q)
            xi(1:nv4, 7 + i) = xi(1:nv4, 7 + i) + ki(j)*src%bx(1:nv4, l, q) - &
                 ki(l)*src%bx(1:nv4, j, q)
          end do
        end if
        cycle
      end if
      vr = src%wr(q)*(s1 - tv(q, 1) - real(fac(2))*tv(q, 2))
      vi = src%wr(q)*(s2 - aimag(fac(2))*tv(q, 2))
      pr(1:n) = pr(1:n) + vr*src%mv(1:n, q)
      pi(1:n) = pi(1:n) + vi*src%mv(1:n, q)
      if (src%grad) then
        vd = (ik*r(q) - 1)*cmplx(s1, s2, dp)*i1*i1 - fac(3)*tv(q, 3) - &
             fac(4)*tv(q, 4) - fac(5)*tv(q, 5)
        vr = src%wr(q)*real(vd)
        vi = src%wr(q)*aimag(vd)
        qr(1:n) = qr(1:n) + vr*src%mv(1:n, q)
        qi(1:n) = qi(1:n) + vi*src%mv(1:n, q)
      end if
    end do
    pm(1:src%n1) = pm(1:src%n1) + cmplx(pr(1:src%n1), pi(1:src%n1), dp)
    if (src%grad) qm(1:src%n3) = qm(1:src%n3) + cmplx(qr(1:src%n3), qi(1:src%n3), dp)
    if (src%rot) then
      call rot_potentials(src, u, j1, j2, d0, pm, qm, xr, xi, a, phi, dphi, cc)
      return
    end if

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


!=========================================================================================
! Rotated source: potentials from the moments pm (4 pi g, degree dg) and qm (4 pi g'/R,
! degree dk) of the monomials of rho = u - u0, and the exact sums xr + i xi (lane, 10):
! a, phi, dphi, cc.  Frame: tangents j1, j2 and d0 = y(u0) - x.  Taylor weights, eq.
! (12.22): b = (fh1 P1 + fh2 P2), P = (g j) / jd to degree rot_t in 1 / jd; the sums run
! over the monomials of fh (tables tb), not over the product polynomials.

  pure subroutine rot_potentials(src, u, j1, j2, d0, pm, qm, xr, xi, a, phi, dphi, cc)
    implicit none

! Parameters
    type(pm_cnear_src), intent(in) :: src
    real(dp), intent(in) :: u(2), j1(3), j2(3), d0(3), xr(:, :), xi(:, :)
    complex(dp), intent(in) :: pm(:), qm(:)
    complex(dp), intent(out) :: a(:, :), phi(:), dphi(:, :), cc(:, :)

! Local variables
    integer, parameter :: n4 = 15, n6 = (rot_d + 1)*(rot_d + 2)/2, nc = 10
    real(dp), parameter :: choose(0:3, 0:3) = reshape([1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
         1.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 2.0_dp, 1.0_dp, 0.0_dp, 1.0_dp, 3.0_dp, &
         3.0_dp, 1.0_dp], [4, 4])
    real(dp) :: jp(3, 3, 2), g(6, 3), det(n4), dl(n4), pw(n4), tmp(n4), inv(n4)
    real(dp) :: invt(n4), qv(10), pp(n6, 3, 2), gg(n6, 3), ds(6, 3), pu(0:3), pv(0:3)
    real(dp) :: e
    complex(dp) :: p1(nm), p2(nm), qq(nm, 3), tb(mf, 2, nc), tu(mf, 2, nc), val(nc)
    integer :: p, m, ic, c, i, j, l, ia, ib, ja, jb, ncomp

    p = src%p
    m = (p + 1)*(p + 2)/2
    ! Tangents and metric as polynomials of rho.
    do ic = 1, 3
      jp(:, ic, 1) = [j1(ic), src%h(ic, 1), src%h(ic, 2)]
      jp(:, ic, 2) = [j2(ic), src%h(ic, 2), src%h(ic, 3)]
    end do
    g = 0
    do ic = 1, 3
      call pacc(jp(:, ic, 1), 1, jp(:, ic, 1), 1, 2, 1.0_dp, g(:, 1))
      call pacc(jp(:, ic, 1), 1, jp(:, ic, 2), 1, 2, 1.0_dp, g(:, 2))
      call pacc(jp(:, ic, 2), 1, jp(:, ic, 2), 1, 2, 1.0_dp, g(:, 3))
    end do
    det = 0
    call pacc(g(:, 1), 2, g(:, 3), 2, 4, 1.0_dp, det)
    call pacc(g(:, 2), 2, g(:, 2), 2, 4, -1.0_dp, det)
    ! 1 / jd = (1 + dl)^(-1/2) / sqrt(det0) to degree rot_t + 1; invt: degree rot_t.
    dl = det/det(1)
    dl(1) = 0
    pw = 0
    pw(1) = 1
    inv = pw
    do i = 1, rot_t + 1
      tmp = 0
      call pacc(pw, rot_t + 1, dl, rot_t + 1, rot_t + 1, 1.0_dp, tmp)
      pw = tmp
      inv = inv + bin(i)*pw
    end do
    inv = inv/sqrt(det(1))
    invt = inv
    invt(mi(rot_t + 1, 0):) = 0
    pp = 0
    do ic = 1, 3
      qv = 0
      call pacc(g(:, 1), 2, jp(:, ic, 2), 1, 3, 1.0_dp, qv)
      call pacc(g(:, 2), 2, jp(:, ic, 1), 1, 3, -1.0_dp, qv)
      call pacc(qv, 3, invt, rot_t, rot_d, 1.0_dp, pp(:, ic, 1))
      qv = 0
      call pacc(g(:, 2), 2, jp(:, ic, 2), 1, 3, 1.0_dp, qv)
      call pacc(g(:, 3), 2, jp(:, ic, 1), 1, 3, -1.0_dp, qv)
      call pacc(qv, 3, invt, rot_t, rot_d, 1.0_dp, pp(:, ic, 2))
    end do
    gg = 0
    do i = 1, 3
      call pacc(g(:, i), 2, inv, rot_t + 1, rot_d, 1.0_dp, gg(:, i))
    end do

    ! Tables tb (f, c, comp): potential comp of the weight rho^f in fh_c.  comp 1:3 a,
    ! 4 phi, 5:7 dphi, 8:10 cc.  Derivatives go to the moments: p1 = d1, p2 = d2.
    ncomp = merge(nc, 4, src%grad)
    tb(1:m, :, 1:ncomp) = 0
    do ic = 1, 3
      call adj(pp(:, ic, 1), rot_d, pm, p, 1.0_dp, tb(:, 1, ic))
      call adj(pp(:, ic, 2), rot_d, pm, p, 1.0_dp, tb(:, 2, ic))
    end do
    call shift(pm, src%dg, p1, p2)
    call adj(gg(:, 2), rot_d, p1, p, -1.0_dp, tb(:, 1, 4))
    call adj(gg(:, 1), rot_d, p2, p, 1.0_dp, tb(:, 1, 4))
    call adj(gg(:, 3), rot_d, p1, p, -1.0_dp, tb(:, 2, 4))
    call adj(gg(:, 2), rot_d, p2, p, 1.0_dp, tb(:, 2, 4))
    if (src%grad) then
      ! D = y - x = d0 + J rho + H rho rho / 2; qq = moments of D g'/R.
      do ic = 1, 3
        ds(:, ic) = [d0(ic), j1(ic), j2(ic), src%h(ic, 1)/2, src%h(ic, 2), &
             src%h(ic, 3)/2]
      end do
      qq(1:src%n1, :) = 0
      do ic = 1, 3
        call adj(ds(:, ic), 2, qm, src%dg, 1.0_dp, qq(:, ic))
      end do
      do i = 1, 3
        j = 1 + mod(i, 3)
        l = 1 + mod(j, 3)
        do c = 1, 2
          call adj(pp(:, l, c), rot_d, qq(:, j), p, -1.0_dp, tb(:, c, 7 + i))
          call adj(pp(:, j, c), rot_d, qq(:, l), p, 1.0_dp, tb(:, c, 7 + i))
        end do
        call shift(qq(:, i), src%dg, p1, p2)
        call adj(gg(:, 2), rot_d, p1, p, 1.0_dp, tb(:, 1, 4 + i))
        call adj(gg(:, 1), rot_d, p2, p, -1.0_dp, tb(:, 1, 4 + i))
        call adj(gg(:, 3), rot_d, p1, p, 1.0_dp, tb(:, 2, 4 + i))
        call adj(gg(:, 2), rot_d, p2, p, -1.0_dp, tb(:, 2, 4 + i))
      end do
    end if
    ! Monomials of u = u0 + rho: tu (u^a v^b) = sum C(a, i) C(b, j) u0^(a - i, b - j) tb.
    pu(0) = 1
    pv(0) = 1
    do i = 1, p
      pu(i) = pu(i - 1)*u(1)
      pv(i) = pv(i - 1)*u(2)
    end do
    tu(1:m, :, 1:ncomp) = 0
    do ia = 0, p
      do ib = 0, p - ia
        do ja = 0, ia
          do jb = 0, ib
            e = choose(ja, ia)*choose(jb, ib)*pu(ia - ja)*pv(ib - jb)
            tu(mi(ia, ib), :, 1:ncomp) = tu(mi(ia, ib), :, 1:ncomp) + &
                 e*tb(mi(ja, jb), :, 1:ncomp)
          end do
        end do
      end do
    end do
    do ib = 1, src%nbf
      do c = 1, ncomp
        val(c) = sum(src%fm(ib, 1:m, 1)*tu(1:m, 1, c)) + &
             sum(src%fm(ib, 1:m, 2)*tu(1:m, 2, c))
        val(c) = (val(c) + cmplx(xr(ib, c), xi(ib, c), dp))/pi4
      end do
      a(:, ib) = val(1:3)
      phi(ib) = val(4)
      if (src%grad) then
        dphi(:, ib) = val(5:7)
        cc(:, ib) = val(8:10)
      end if
    end do

! Finished
    return
  end subroutine rot_potentials


!=========================================================================================
! Moments of the derivatives: p1 (a, b) = a mo (a - 1, b), p2 (a, b) = b mo (a, b - 1),
! a + b <= d.

  pure subroutine shift(mo, d, p1, p2)
    implicit none

! Parameters
    complex(dp), intent(in) :: mo(:)
    integer, value :: d
    complex(dp), intent(out) :: p1(:), p2(:)

! Local variables
    integer :: a, b

    do a = 0, d
      do b = 0, d - a
        p1(mi(a, b)) = 0
        p2(mi(a, b)) = 0
        if (a.ge.1) p1(mi(a, b)) = a*mo(mi(a - 1, b))
        if (b.ge.1) p2(mi(a, b)) = b*mo(mi(a, b - 1))
      end do
    end do

! Finished
    return
  end subroutine shift

end module pm_cnear
