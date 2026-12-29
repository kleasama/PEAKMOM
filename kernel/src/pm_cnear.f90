! Curved near route: potentials of the functions of a quadratic triangle T' at a point x
! (handbook sec:cv-near).  Series about the nearest point u0:
!   R^2 = R0^2 + c3 + c4,  R0^2 = w^2 + |s|^2,  s = L^T (u - u0),  G = L L^T.
! Terms c3^i c4^l R0^d by static moments M^d_ab of the image triangle T*; remainder by a
! fixed rule on T'.
! Map tools (node_inverse to pm_crot_weights): also for the other curved modules.

module pm_cnear
! Constants
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
  use pm_kinds, only: dp, pi4
! Interfaces
  use pm_shapes, only: pm_max_shapes, pm_shape_nodes
  use pm_quadrature, only: pm_gauss_1d, pm_gauss_max_n
  use pm_geom, only: cross3
  use pm_fmath, only: pm_eik, pm_flog, pm_fatan2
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
  public :: pm_cnear_gmax, pm_cnear_nd
  public :: pm_cnear_closest, pm_cnear_line, pm_cnear_tri_dist

! Constant definitions
! Weight degrees p + 1 (g), p + 3 (g'/R); rotated source (eq:cv-rott): 1 / |j1 x j2| to
! degree rot_t adds rot_t + 2.
  integer, parameter :: wmax = 6
  integer, parameter :: nmp = (wmax + 1)*(wmax + 2)/2
  integer, parameter :: rot_t = 3
  integer, parameter :: rot_d = 3 + rot_t
  integer, parameter :: wtop = 8 + rot_t
  integer, parameter :: nm = (wtop + 1)*(wtop + 2)/2
  integer, parameter :: mf = pm_max_shapes
! Index mi (a, b) of the monomial u^a v^b: degree blocks, b rising in a block.
  integer, private :: i0, j0
  integer, parameter :: mi(-1:wtop, -1:wtop) = reshape([(((i0 + j0)*(i0 + j0 + 1)/2 + &
       j0 + 1, i0 = -1, wtop), j0 = -1, wtop)], [wtop + 2, wtop + 2])
! Binomial coefficients of (1 + x)^(-1/2).
  real(dp), parameter :: bin(0:4) = [1.0_dp, -0.5_dp, 0.375_dp, -0.3125_dp, &
       0.2734375_dp]
! Remainder rule: most points per dimension; points per chunk (fixed strides keep the
! loops in SIMD lanes; 80 kB of stack).
  integer, parameter :: pm_cnear_rem_max = 32, nrc = 256
! Rotated source: points per block of the monomials of rho.
  integer, parameter :: nch = 32
! Static moments M^d_ab: d = 2 id - id_off, id = 0 .. nd; a + b <= gmax (<= 1 at nd).
  integer, parameter :: pm_cnear_nd = 12
  integer, parameter :: pm_cnear_gmax = 12 + wtop
  integer, parameter :: nd = pm_cnear_nd, gmax = pm_cnear_gmax, id_off = 11
! Edge integrals J^d_c: d = 2 jd - jd_off, jd = 0 .. nj.
  integer, parameter :: nj = 15, jd_off = 9
! Odd powers R^d of the end distances of an edge: d = pow_lo .. pow_hi.
  integer, parameter :: pow_lo = -13, pow_hi = 2*nj - jd_off + 2
! Edge series (eq:cv-jdown): r^2 < series_u R^2 at the near end.
  real(dp), parameter :: series_u = 0.2_dp
  integer, parameter :: series_terms = 24
  real(dp), parameter :: w_min = 1.0e-150_dp
! Newton steps of the nearest point (3 leave grad phi 2e-6 at sagitta / chord 0.14).
  integer, parameter :: newton = 4
! Step halvings of the nearest point when the metric is not positive definite.
  integer, parameter :: newton_halve = 6
! Series (eq:cv-series) not used where |R^2 / R0^2 - 1| exceeds series_max at a sample of
! T' (step 1 / series_grid): graded plain rule, n x n points per part, n >= graded_n
! (kd band graded_kd).
  real(dp), parameter :: series_max = 0.2_dp
  integer, parameter :: series_grid = 4
! Thin image T*: same where that number times (g11 + g22)^2 / det exceeds series_thin.
  real(dp), parameter :: series_thin = 1.8_dp
! Rotated source: same where |jd^2 / jd^2 (u0) - 1| exceeds rot_max (series of 1 / jd).
  real(dp), parameter :: rot_max = 0.4_dp
  real(dp), parameter :: graded_kd(4) = [2.0_dp, 4.0_dp, 8.0_dp, 12.0_dp]
  integer, parameter :: graded_n(5) = [14, 16, 18, 22, 28]
! Point on T': foot distance within on_tol sizes (grad phi loses 1e-6 at 1e-10 off T').
  real(dp), parameter :: on_tol = 1.0e-10_dp
! Closest points of two quadratic maps: start grid step, Gauss-Newton steps.
  integer, parameter :: close_grid = 4, close_steps = 6
! Series terms (eq:cv-tq), one per column: group tg, power td of R0, powers ti of c3 and
! tl of c4, coefficient tc.  Group factors (fac): 1 g 1; 2 g -k^2/2; 3 g k^4/24;
! 4 g'/R -1; 5 g'/R -k^2/2; 6 g'/R k^4/8; 7 g'/R -k^6/144.  Groups 3, 7: R0^3 only.
  integer, parameter :: nterm = 24, nterm_g = 9, ngroup = 7, ngroup_g = 3
  integer, parameter :: tg(nterm) = [ &
         1,   1,   1,   1,   1,   1,   2,   2,   3,   4,   4,   4, &
         4,   4,   4,   4,   4,   4,   5,   5,   5,   5,   6,   7]
  integer, parameter :: td(nterm) = [ &
        -1,  -3,  -5,  -7,  -3,  -5,   1,  -1,   3,  -3,  -5,  -7, &
        -9, -11,  -5,  -7,  -9,  -7,  -1,  -3,  -5,  -3,   1,   3]
  integer, parameter :: ti(nterm) = [ &
         0,   1,   2,   3,   0,   1,   0,   1,   0,   0,   1,   2, &
         3,   4,   0,   1,   2,   0,   0,   1,   2,   0,   0,   0]
  integer, parameter :: tl(nterm) = [ &
         0,   0,   0,   0,   1,   1,   0,   0,   0,   0,   0,   0, &
         0,   0,   1,   1,   1,   2,   0,   0,   0,   1,   0,   0]
  real(dp), parameter :: tc(nterm) = [ &
       1.0_dp, -0.5_dp, 0.375_dp, -0.3125_dp, -0.5_dp, 0.75_dp, &
       1.0_dp, 0.5_dp, 1.0_dp, 1.0_dp, -1.5_dp, 1.875_dp, &
       -2.1875_dp, 2.4609375_dp, -1.5_dp, 3.75_dp, -6.5625_dp, 1.875_dp, &
       1.0_dp, -0.5_dp, 0.375_dp, -0.5_dp, 1.0_dp, 1.0_dp]
! Series level 0 frozen; 1 mild (source sagitta / chord <= mild_q), terms 4, 6, 14, 17,
! 18 out.  Terms of level lv: tset(1:tnt(lv), lv), the tng(lv) g terms first.
  real(dp), parameter :: mild_q = 0.015_dp
  integer, parameter :: tng(0:1) = [9, 7], tnt(0:1) = [24, 19]
  integer, parameter :: tset(nterm, 0:1) = reshape([ &
         1,   2,   3,   4,   5,   6,   7,   8,   9,  10,  11,  12, &
        13,  14,  15,  16,  17,  18,  19,  20,  21,  22,  23,  24, &
         1,   2,   3,   5,   7,   8,   9,  10,  11,  12,  13,  15, &
        16,  19,  20,  21,  22,  23,  24,   0,   0,   0,   0,   0], [nterm, 2])
! Number fid(i, l) of the form c3^i c4^l (column l), degree 3 i + 4 l <= fmax.
  integer, parameter :: nform = 9, fmax = 12
  integer, parameter :: fid(0:4, 0:2) = reshape([ &
       1, 2, 3, 4, 5, &
       6, 8, 9, 0, 0, &
       7, 0, 0, 0, 0], [5, 3])

! Type definitions
! Source of a near pair.  Map c, flat projection (e, gi), second derivatives h, quartic
! c4.  Monomial coefficients of the weights: wf (J fh, dh; degree
! dg, n1 terms), wy (y x J fh, y dh; degree dk, n3 terms); fm of fh.  Remainder rule ur,
! wr, yr = y(ur), mv = monomials at ur; rotated: bx (lane, 4, nr) = n x J fh, div_s.
! Degrees lo .. hi of M^d_ab per d; series level lv; grad: g'/R wanted; rot: n x f;
! plain: graded rule only.
! Arrays over the nr rule points are on the heap: a small stack (1 MB) is enough.
  type pm_cnear_src
    integer :: p = 0, nbf = 0, ng = 0, nr = 0, n1 = 0, n3 = 0, dg = 0, dk = 0, lv = 0
    logical :: grad = .false., rot = .false., plain = .false.
    complex(dp) :: k
    real(dp) :: c(3, 6), e(3, 2), gi(3), h(3, 3), c4(0:4)
    real(dp) :: wf(pm_max_bf, 4, nmp), wy(pm_max_bf, 6, nmp), fm(pm_max_bf, mf, 2)
    real(dp), allocatable :: ur(:, :), wr(:), yr(:, :), mv(:, :), bx(:, :, :)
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
! Source data: map c, degree p, nbf functions with tables fh (2, m, nbf), dh (m, nbf) at
! the Lagrange nodes, remainder rule nrem x nrem; grad: g'/R wanted; rot: n x f; plain:
! graded rule only, at least nrem points.

  pure subroutine pm_cnear_setup(c, p, nbf, fh, dh, k, nrem, grad, rot, plain, src)
    implicit none

! Parameters
    real(dp), intent(in) :: c(3, 6)
    integer, value :: p, nbf
    real(dp), intent(in) :: fh(:, :, :), dh(:, :)
    complex(dp), value :: k
    integer, value :: nrem
    logical, value :: grad, rot, plain
    type(pm_cnear_src), intent(out) :: src

! Local variables
    integer, parameter :: ms = pm_max_shapes
    real(dp) :: g(pm_gauss_max_n), gw(pm_gauss_max_n), vm(ms, 2*ms)
    real(dp) :: j1(nm, 3), j2(nm, 3), yy(nm, 3), f1(nm), f2(nm), fd(nm), jf(nm, 3)
    real(dp) :: t1(nm), t2(nm), a11, a12, a22, det, u, v, sq
    integer :: m, i, j, q, a, b, ib, ic, i1, i2, st, n, d, deg

    src%p = p
    src%nbf = nbf
    src%k = k
    src%grad = grad
    src%rot = rot
    src%plain = plain
    src%c = c
    ! Level by the largest sagitta / chord of the edges (as sagitta_q of pm_corders, other
    ! rounding: do not merge).
    sq = max(norm2(c(:, 4))/norm2(c(:, 2) + c(:, 4)), norm2(c(:, 6))/ &
         norm2(c(:, 3) + c(:, 6)), norm2(c(:, 4) - c(:, 5) + c(:, 6))/ &
         norm2(c(:, 3) + c(:, 6) - c(:, 2) - c(:, 4)))/4
    src%lv = merge(1, 0, sq.le.mild_q)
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

    ! Map polynomials: tangents j1, j2, point yy.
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
    ! Weights (lane, component, monomial): J fh and dh (degree p + 1); y x J fh and y dh
    ! (degree p + 3); padding zero.
    if (.not.rot) then
      src%wf = 0
      src%wy = 0
    end if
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
        src%wf(ib, ic, :) = jf(1:nmp, ic)
        call pmul(yy(:, ic), 2, fd, p, t1)
        src%wy(ib, 3 + ic, :) = t1(1:nmp)
      end do
      src%wf(ib, 4, :) = fd(1:nmp)
      do ic = 1, 3
        i1 = mod(ic, 3) + 1
        i2 = mod(ic + 1, 3) + 1
        call pmul(yy(:, i1), 2, jf(:, i2), p + 1, t1)
        call pmul(yy(:, i2), 2, jf(:, i1), p + 1, t2)
        src%wy(ib, ic, :) = t1(1:nmp) - t2(1:nmp)
      end do
    end do

    ! Remainder rule: collapsed Gauss n x n on the reference triangle.
    n = min(max(nrem, 1), pm_cnear_rem_max)
    d = 1 + count(abs(k)*sqrt(max(a11, a22, a11 + a22 - 2*a12)).gt.graded_kd)
    src%ng = max(n, graded_n(d))
    if (plain) n = 1
    call pm_gauss_1d(n, g, gw, st)
    src%nr = n*n
    allocate (src%ur(2, n*n), src%wr(n*n), src%yr(3, n*n), src%mv(nmp, n*n))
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
    ! Rotated source: exact weights at the rule points.
    if (rot) then
      n = 4*((nbf + 3)/4)
      src%fm(nbf + 1:n, 1:m, :) = 0
      allocate (src%bx(n, 4, src%nr))
      do q = 1, src%nr
        call pm_crot_weights(c, p, n, src%fm, src%ur(:, q), src%bx(:, :, q))
      end do
    end if

    ! Degrees of M^d_ab: need of each term, then M^(d+2) two lower (eq:mab).
    src%lo = gmax + 1
    src%hi = -1
    do j = 1, merge(tnt(src%lv), tng(src%lv), grad)
      i = tset(j, src%lv)
      d = (td(i) + id_off)/2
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
! Map tools, used by the other curved modules too: from here to pm_crot_weights.
!=========================================================================================
! vm (:, m + 1:2 m): inverse node matrix of degree p, monomial coefficients from nodal
! values (Gauss-Jordan with pivots).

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
! Monomial coefficients fm (lane, m, 1:2) of the tables fh (2, m, nbf); other lanes zero.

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
! Closest parameters s, t and distance d = |a(s) - b(t)| of the quadratic maps a, b
! (3, 6) with na, nb variables (0 point, 1 curve on [0, 1], 2 free surface).  Grid start,
! then Gauss-Newton; a curve variable stays at an end while the gradient points out.

  pure subroutine pm_cnear_closest(a, na, b, nb, s, t, d)
    implicit none

! Parameters
    real(dp), intent(in) :: a(3, 6), b(3, 6)
    integer, value :: na, nb
    real(dp), intent(out) :: s(2), t(2), d

! Local variables
    integer, parameter :: ng = (close_grid + 1)*(close_grid + 2)/2
    real(dp) :: ga(2, ng), gb(2, ng), ya(3, ng), yb(3, ng), z(4), r(3), jm(3, 4)
    real(dp) :: g(4), h(4, 4), best, e
    integer :: n, ma, mb, i, j, l, it, nf, f(4)
    logical :: cut

    call grid(na, ga, ma)
    call grid(nb, gb, mb)
    do i = 1, ma
      ya(:, i) = eval(a, ga(:, i))
    end do
    do j = 1, mb
      yb(:, j) = eval(b, gb(:, j))
    end do
    best = huge(best)
    do i = 1, ma
      do j = 1, mb
        e = sum((ya(:, i) - yb(:, j))**2)
        if (e.lt.best) then
          best = e
          s = ga(:, i)
          t = gb(:, j)
        end if
      end do
    end do
    n = na + nb
    z(1:na) = s(1:na)
    z(na + 1:n) = t(1:nb)
    do it = 1, close_steps
      s(1:na) = z(1:na)
      t(1:nb) = z(na + 1:n)
      r = eval(a, s) - eval(b, t)
      call tangents(a, s, na, jm(:, 1:na))
      call tangents(b, t, nb, jm(:, na + 1:n))
      jm(:, na + 1:n) = -jm(:, na + 1:n)
      ! Free variables.
      nf = 0
      do i = 1, n
        g(i) = dot_product(jm(:, i), r)
        cut = (i.le.na .and. na.eq.1) .or. (i.gt.na .and. nb.eq.1)
        if (cut .and. ((z(i).le.0 .and. g(i).gt.0) .or. (z(i).ge.1 .and. &
             g(i).lt.0))) cycle
        nf = nf + 1
        f(nf) = i
      end do
      if (nf.eq.0) exit
      do i = 1, nf
        do j = 1, nf
          h(i, j) = dot_product(jm(:, f(i)), jm(:, f(j)))
        end do
        h(i, i) = h(i, i)*(1 + 1.0e-12_dp) + tiny(1.0_dp)
        g(i) = -dot_product(jm(:, f(i)), r)
      end do
      ! Cholesky solve of h dz = g.
      do j = 1, nf
        h(j, j) = sqrt(h(j, j) - sum(h(j, 1:j - 1)**2))
        do i = j + 1, nf
          h(i, j) = (h(i, j) - sum(h(i, 1:j - 1)*h(j, 1:j - 1)))/h(j, j)
        end do
      end do
      do i = 1, nf
        g(i) = (g(i) - sum(h(i, 1:i - 1)*g(1:i - 1)))/h(i, i)
      end do
      do i = nf, 1, -1
        g(i) = (g(i) - sum(h(i + 1:nf, i)*g(i + 1:nf)))/h(i, i)
      end do
      do l = 1, nf
        i = f(l)
        z(i) = z(i) + g(l)
        cut = (i.le.na .and. na.eq.1) .or. (i.gt.na .and. nb.eq.1)
        if (cut) z(i) = min(max(z(i), 0.0_dp), 1.0_dp)
      end do
    end do
    s(1:na) = z(1:na)
    t(1:nb) = z(na + 1:n)
    d = norm2(eval(a, s) - eval(b, t))

! Finished
    return

  contains

    ! Start grid of a map with nv variables: points gg (2, m).
    pure subroutine grid(nv, gg, m)
      integer, intent(in) :: nv
      real(dp), intent(out) :: gg(2, ng)
      integer, intent(out) :: m
      integer :: i1, i2

      gg = 0
      m = 1
      if (nv.eq.0) return
      m = 0
      do i1 = 0, close_grid
        do i2 = 0, merge(close_grid - i1, 0, nv.eq.2)
          m = m + 1
          gg(:, m) = [i1, i2]/real(close_grid, dp)
        end do
      end do
    end subroutine grid

    ! Point of the map c at parameters q.
    pure function eval(c, q) result(y)
      real(dp), intent(in) :: c(3, 6), q(2)
      real(dp) :: y(3)

      y = c(:, 1) + q(1)*(c(:, 2) + q(1)*c(:, 4) + q(2)*c(:, 5)) + &
           q(2)*(c(:, 3) + q(2)*c(:, 6))
    end function eval

    ! Tangents jt (3, nv) of the map c at parameters q.
    pure subroutine tangents(c, q, nv, jt)
      real(dp), intent(in) :: c(3, 6), q(2)
      integer, intent(in) :: nv
      real(dp), intent(out) :: jt(:, :)

      if (nv.ge.1) jt(:, 1) = c(:, 2) + 2*q(1)*c(:, 4) + q(2)*c(:, 5)
      if (nv.eq.2) jt(:, 2) = c(:, 3) + q(1)*c(:, 5) + 2*q(2)*c(:, 6)
    end subroutine tangents
  end subroutine pm_cnear_closest


!=========================================================================================
! Curve q (columns 1, 2, 4: 1, t, t^2) of the map c on the reference line r0 + t dr.

  pure subroutine pm_cnear_line(c, r0, dr, q)
    implicit none

! Parameters
    real(dp), intent(in) :: c(3, 6), r0(2), dr(2)
    real(dp), intent(out) :: q(3, 6)

    q = 0
    q(:, 1) = c(:, 1) + r0(1)*(c(:, 2) + r0(1)*c(:, 4) + r0(2)*c(:, 5)) + &
         r0(2)*(c(:, 3) + r0(2)*c(:, 6))
    q(:, 2) = dr(1)*(c(:, 2) + 2*r0(1)*c(:, 4) + r0(2)*c(:, 5)) + &
         dr(2)*(c(:, 3) + r0(1)*c(:, 5) + 2*r0(2)*c(:, 6))
    q(:, 4) = dr(1)*(dr(1)*c(:, 4) + dr(2)*c(:, 5)) + dr(2)*dr(2)*c(:, 6)

! Finished
    return
  end subroutine pm_cnear_line


!=========================================================================================
! Distance d of the point x to the closed curved triangle c; r: closest reference point.

  pure subroutine pm_cnear_tri_dist(c, x, d, r)
    implicit none

! Parameters
    real(dp), intent(in) :: c(3, 6), x(3)
    real(dp), intent(out) :: d, r(2)

! Local variables
    real(dp), parameter :: corner(2, 4) = reshape([0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, &
         0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp], [2, 4])
    real(dp) :: p(3, 6), q(3, 6), s(2), t(2), de
    integer :: l

    p = 0
    p(:, 1) = x
    call pm_cnear_closest(p, 0, c, 2, s, r, d)
    if (r(1).ge.0 .and. r(2).ge.0 .and. r(1) + r(2).le.1) return
    d = huge(d)
    do l = 1, 3
      call pm_cnear_line(c, corner(:, l), corner(:, l + 1) - corner(:, l), q)
      call pm_cnear_closest(p, 0, q, 1, s, t, de)
      if (de.lt.d) then
        d = de
        r = corner(:, l) + t(1)*(corner(:, l + 1) - corner(:, l))
      end if
    end do

! Finished
    return
  end subroutine pm_cnear_tri_dist


!=========================================================================================
! Rotated weights (eq:cv-rot) at u, lanes 1 to nv (multiple of 4): w (a, 1:3) =
! n x J fh_a |j1 x j2|, w (a, 4) = div_s (n x f_a) |j1 x j2|; map c, monomial
! coefficients fm (lane, m, 1:2), padding zero.  lane_source (pm_curved) has the same
! metric block over lanes: change both.

  pure subroutine pm_crot_weights(c, p, nv, fm, u, w)
    implicit none

! Parameters
    real(dp), intent(in) :: c(3, 6), fm(pm_max_bf, mf, 2), u(2)
    integer, value :: p, nv
    real(dp), intent(out), contiguous :: w(:, :)

! Local variables
    real(dp) :: mo(mf), m1(mf), m2(mf), pu(-1:3), pv(-1:3), j1(3), j2(3), h(3, 3)
    real(dp) :: g11, g12, g22, det, jd, q1(3), q2(3), d11(2), d12(2), d22(2), dd(2)
    real(dp) :: f1(4), f2(4), fu1(4), fu2(4), fv1(4), fv2(4), c1, c2, q12, q22, q11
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
    ! Metric derivatives.
    d11 = 2*[dot_product(j1, h(:, 1)), dot_product(j1, h(:, 2))]
    d12 = [dot_product(h(:, 1), j2) + dot_product(j1, h(:, 2)), &
         dot_product(h(:, 2), j2) + dot_product(j1, h(:, 3))]
    d22 = 2*[dot_product(j2, h(:, 2)), dot_product(j2, h(:, 3))]
    dd = d11*g22 + g11*d22 - 2*g12*d12
    ! n_c = g_c1 f1 + g_c2 f2; div = -(d1 n2 - d2 n1)/jd + (n2 dd1 - n1 dd2)/(2 jd det).
    c1 = (d11(2) - d12(1))/jd + (g12*dd(1) - g11*dd(2))/(2*jd*det)
    c2 = (d12(2) - d22(1))/jd + (g22*dd(1) - g12*dd(2))/(2*jd*det)
    q12 = g12/jd
    q22 = g22/jd
    q11 = g11/jd
    ! fh and its derivatives in lanes.
    do a = 1, nv, 4
      f1 = 0
      f2 = 0
      fu1 = 0
      fu2 = 0
      fv1 = 0
      fv2 = 0
      do i = 1, m
        f1 = f1 + mo(i)*fm(a:a + 3, i, 1)
        f2 = f2 + mo(i)*fm(a:a + 3, i, 2)
        fu1 = fu1 + m1(i)*fm(a:a + 3, i, 1)
        fu2 = fu2 + m1(i)*fm(a:a + 3, i, 2)
        fv1 = fv1 + m2(i)*fm(a:a + 3, i, 1)
        fv2 = fv2 + m2(i)*fm(a:a + 3, i, 2)
      end do
      w(a:a + 3, 1) = f1*q1(1) + f2*q2(1)
      w(a:a + 3, 2) = f1*q1(2) + f2*q2(2)
      w(a:a + 3, 3) = f1*q1(3) + f2*q2(3)
      w(a:a + 3, 4) = c1*f1 + c2*f2 - q12*fu1 - q22*fu2 + q11*fv1 + q12*fv2
    end do

! Finished
    return
  end subroutine pm_crot_weights


!=========================================================================================
! c = c + s a b for monomial vectors of degrees da, db; terms above degree cap dropped.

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
! pacc with b, c in four lanes.

  pure subroutine pacl(a, da, b, db, cap, s, c)
    implicit none

! Parameters
    real(dp), intent(in) :: a(*), b(4, *)
    integer, value :: da, db, cap
    real(dp), value :: s
    real(dp), intent(inout) :: c(4, *)

! Local variables
    real(dp) :: e
    integer :: a1, a2, d, i, j, l

    do a1 = 0, da
      do a2 = 0, da - a1
        e = s*a(mi(a1, a2))
        do d = 0, min(db, cap - a1 - a2)
          i = mi(a1 + d, a2)
          j = mi(d, 0)
          do l = 0, d
            c(:, i + l) = c(:, i + l) + e*b(:, j + l)
          end do
        end do
      end do
    end do

! Finished
    return
  end subroutine pacl


!=========================================================================================
! tr + i ti (lane, f) = sum_m pl (lane, m) mo (f + m): moments of the polynomials pl
! (nl lanes, multiple of 4, degree dl) times each monomial f of degree <= df.

  pure subroutine adj(pl, nl, dl, mo, df, tr, ti)
    implicit none

! Parameters
    real(dp), intent(in) :: pl(:, :)
    integer, value :: nl, dl, df
    complex(dp), intent(in) :: mo(:)
    real(dp), intent(out) :: tr(:, :), ti(:, :)

! Local variables
    real(dp) :: ar(4), ai(4), er, ei
    integer :: b1, b2, d, f, i, j, l, lb

    do b1 = 0, df
      do b2 = 0, df - b1
        f = mi(b1, b2)
        do lb = 1, nl, 4
          ar = 0
          ai = 0
          do d = 0, dl
            i = mi(d, 0)
            j = mi(d + b1, b2)
            do l = 0, d
              er = real(mo(j + l))
              ei = aimag(mo(j + l))
              ar = ar + pl(lb:lb + 3, i + l)*er
              ai = ai + pl(lb:lb + 3, i + l)*ei
            end do
          end do
          tr(lb:lb + 3, f) = ar
          ti(lb:lb + 3, f) = ai
        end do
      end do
    end do

! Finished
    return
  end subroutine adj


!=========================================================================================
! md(a, b, id) = M^d_ab = int_pv s1^a s2^b (w^2 + |s|^2)^(d/2) ds, d = 2 id - id_off, for
! lo(id) <= a + b <= hi(id) (M^d_00 for d >= -3; eq:m00, eq:mab, eq:cv-jdown); others not
! set.

  pure subroutine pm_cnear_static(pv, w, lo, hi, md)
    implicit none

! Parameters
    real(dp), intent(in) :: pv(2, 3)
    real(dp), value :: w
    integer, intent(in) :: lo(0:nd), hi(0:nd)
    real(dp), intent(inout) :: md(0:gmax, 0:gmax, 0:nd)

! Local variables
    real(dp) :: s1(0:nj, 0:gmax, 0:gmax), s2(0:nj, 0:gmax), ps(0:nj)
    real(dp) :: jq(0:nj + 1, 0:gmax), ee(4, 0:gmax, 0:1), e4(4), bat(0:gmax, 0:gmax)
    integer :: gl(0:(nj - 3)/4), jl4, jh, cur, prv, m1, m2
    real(dp) :: fs, ts, qa, qp
    logical :: xd
    real(dp) :: pp(pow_lo:pow_hi), pq(pow_lo:pow_hi)
    real(dp) :: cen(2), a(2), b(2), t(2), mo(2), p, sm, sp, r2, rm, rp, f1, f2, e, len
    real(dp) :: near, far, an, af, in2, if2, ck, tot, r(3, 3), rn(3), num, den, om
    integer :: ghi(0:nj), gtop, l, lb, d, jd, c, k, ia, ib, g, id

    w = max(w, w_min)
    ! Degrees of the edge sums at d: one below those of M^(d-2); lane blocks of 4 powers
    ! from jl4 to jh, degrees to gl per block.
    ghi = -1
    ghi(0:nd) = hi - 1
    gtop = maxval(ghi)
    jl4 = nj
    jh = -1
    gl = -1
    do jd = 0, nj
      if (ghi(jd).lt.0) cycle
      jl4 = min(jl4, 4*(jd/4))
      jh = max(jh, 4*(jd/4))
      gl(ishft(jd, -2)) = max(gl(ishft(jd, -2)), ghi(jd))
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
      do d = 3, -pow_lo, 2
        pp(d) = pp(d - 2)*rp*rp
        pq(d) = pq(d - 2)*rm*rm
        pp(-d) = pp(2 - d)*pp(-1)*pp(-1)
        pq(-d) = pq(2 - d)*pq(-1)*pq(-1)
      end do
      do d = 2 - pow_lo, pow_hi, 2
        pp(d) = pp(d - 2)*rp*rp
        pq(d) = pq(d - 2)*rm*rm
      end do
<<<<<<< HEAD
      ! J^d_0: logarithm at d = -1, up by eq:j0, down by eq:cv-jdown.
=======
      ! J^d_0: logarithm at d = -1, up by eq:j0, down by series or eq:cv-jdown.
>>>>>>> origin/audit
      jq(4, 0) = pm_flog(merge((sp + rp)/max(sm + rm, tiny(1.0_dp)), &
           merge((rm - sm)/max(rp - sp, tiny(1.0_dp)), &
           (sp + rp)*(rm - sm)/max(r2, tiny(1.0_dp)), sp.le.0.0_dp), sm.ge.0.0_dp))
      do jd = 5, nj
        d = 2*jd - jd_off
        jq(jd, 0) = (sp*pp(d) - sm*pq(d) + d*r2*jq(jd - 1, 0))/(d + 1)
      end do
      near = min(abs(sm), abs(sp))
      far = max(abs(sm), abs(sp))
      if (sm*sp.gt.0 .and. r2.lt.series_u*(r2 + near*near)) then
        in2 = 1/(r2 + near*near)
        if2 = 1/(r2 + far*far)
        do jd = 3, 0, -1
          c = jd_off - 1 - 2*jd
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
          jq(jd, 0) = tot
        end do
      else
        do jd = 3, 0, -1
          d = 2*jd - jd_off
          jq(jd, 0) = ((d + 3)*jq(jd + 1, 0) - (sp*pp(d + 2) - sm*pq(d + 2)))/ &
               ((d + 2)*max(r2, tiny(1.0_dp)))
        end do
      end if
      ! J^d_1, then J^d_c = J^(d+2)_(c-2) - r^2 J^d_(c-2).
      do jd = 0, nj
        d = 2*jd - jd_off
        jq(jd, 1) = (pp(d + 2) - pq(d + 2))/(d + 2)
      end do
      do c = 2, gtop
        do jd = 0, nj - c/2
          jq(jd, c) = jq(jd + 1, c - 2) - r2*jq(jd, c - 2)
        end do
      end do
      do jd = 0, nj
        ps(jd) = ps(jd) + p*jq(jd, 0)
      end do
      ! Edge sums E_ab = int s1^a s2^b R^d, four powers d per lane block: per degree g
      ! a seed from (f + t s)^g (coefficients bat), then E (i + 1) = (p E_(g-1) (i) -
      ! m' E (i))/m.
      xd = abs(mo(1)).ge.abs(mo(2))
      fs = merge(f2, f1, xd)
      ts = merge(t(2), t(1), xd)
      qa = merge(mo(2)/mo(1), mo(1)/mo(2), xd)
      qp = p/merge(mo(1), mo(2), xd)
      m1 = merge(1, 0, xd)
      m2 = 1 - m1
      bat(0, 0) = 1
      do g = 1, gtop
        bat(0, g) = fs*bat(0, g - 1)
        do c = 1, g - 1
          bat(c, g) = fs*bat(c, g - 1) + ts*bat(c - 1, g - 1)
        end do
        bat(g, g) = ts*bat(g - 1, g - 1)
      end do
      do jd = jl4, jh, 4
        do g = 0, gl(ishft(jd, -2))
          cur = mod(g, 2)
          prv = 1 - cur
          e4 = bat(0, g)*jq(jd:jd + 3, 0)
          do c = 1, g
            e4 = e4 + bat(c, g)*jq(jd:jd + 3, c)
          end do
          ee(:, 0, cur) = e4
          do c = 0, g - 1
            e4 = qp*ee(:, c, prv) - qa*e4
            ee(:, c + 1, cur) = e4
          end do
          ! E (c) is the sum of s1^ia s2^ib, ia = c (xd) or g - c.
          if (l.eq.1) then
            do c = 0, g
              ia = m1*c + m2*(g - c)
              s1(jd:jd + 3, ia, g - ia) = mo(1)*ee(:, c, cur)
            end do
            s2(jd:jd + 3, g) = mo(2)*ee(:, m2*g, cur)
          else
            do c = 0, g
              ia = m1*c + m2*(g - c)
              s1(jd:jd + 3, ia, g - ia) = s1(jd:jd + 3, ia, g - ia) + mo(1)*ee(:, c, cur)
            end do
            s2(jd:jd + 3, g) = s2(jd:jd + 3, g) + mo(2)*ee(:, m2*g, cur)
          end if
        end do
      end do
    end do

    ! Solid angle (magnitude), eq:omega.
    do l = 1, 3
      r(:, l) = [pv(1, l), pv(2, l), -w]
      rn(l) = norm2(r(:, l))
    end do
    num = abs(dot_product(r(:, 1), cross3(r(:, 2), r(:, 3))))
    den = rn(1)*rn(2)*rn(3) + dot_product(r(:, 1), r(:, 2))*rn(3) + &
         dot_product(r(:, 1), r(:, 3))*rn(2) + dot_product(r(:, 2), r(:, 3))*rn(1)
    om = 2*pm_fatan2(num, den)

    ! M^d_00 = omega / w at d = -3, then up; other moments down in d (eq:mab).
    md(0, 0, 4) = om/w
    md(0, 0, 5) = ps(4) - w*om
    do id = 6, nd
      d = 2*id - id_off
      md(0, 0, id) = (ps(id - 1) + d*w*w*md(0, 0, id - 1))/(d + 2)
    end do
    ! Degree 1 at nd: edge sums only.
    if (hi(nd).ge.1) then
      md(1, 0, nd) = s1(nd, 0, 0)/(2*nd - id_off + 2)
      md(0, 1, nd) = s2(nd, 0)/(2*nd - id_off + 2)
    end if
    do id = nd - 1, 0, -1
      d = 2*id - id_off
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
! s (i) += sum_q w (q) mq (q, i), i = 1 .. nw, q = 1 .. nb (multiple of 4).

  pure subroutine mdot(nb, nw, mq, w, s)
    implicit none

! Parameters
    integer, value :: nb, nw
    real(dp), intent(in) :: mq(:, :), w(:)
    real(dp), intent(inout) :: s(:)

! Local variables
    real(dp) :: s4(4)
    integer :: i, q

    do i = 1, nw
      s4 = 0
      do q = 1, nb, 4
        s4 = s4 + w(q:q + 3)*mq(q:q + 3, i)
      end do
      s(i) = s(i) + ((s4(1) + s4(2)) + (s4(3) + s4(4)))
    end do

! Finished
    return
  end subroutine mdot


!=========================================================================================
! sr + i si (lane, c) = sum_m mo (m) w (lane, c, m), m = 1 .. n, c = 1 .. nc; nl lanes
! (multiple of 4).

  pure subroutine wsum(nl, nc, n, w, mo, sr, si)
    implicit none

! Parameters
    integer, value :: nl, nc, n
    real(dp), intent(in) :: w(pm_max_bf, nc, nmp)
    complex(dp), intent(in) :: mo(:)
    real(dp), intent(out) :: sr(:, :), si(:, :)

! Local variables
    real(dp) :: ar(4), ai(4), er(nmp), ei(nmp)
    integer :: c, lb, m

    er(1:n) = real(mo(1:n))
    ei(1:n) = aimag(mo(1:n))
    do c = 1, nc
      do lb = 1, nl, 4
        ar = 0
        ai = 0
        do m = 1, n
          ar = ar + er(m)*w(lb:lb + 3, c, m)
          ai = ai + ei(m)*w(lb:lb + 3, c, m)
        end do
        sr(lb:lb + 3, c) = ar
        si(lb:lb + 3, c) = ai
      end do
    end do

! Finished
    return
  end subroutine wsum


!=========================================================================================
! Lane sums p += sum_q w(q, 1:2) mv(lanes, q); grad: q += w(q, 3:4) mv; n lanes of 4.

  pure subroutine lane_sums(nq, n, grad, wq, mv, pr, pim, qr, qi)
    implicit none

! Parameters
    integer, value :: nq, n
    logical, value :: grad
    real(dp), intent(in) :: wq(nrc, 4), mv(nmp, nq)
    real(dp), intent(inout) :: pr(n), pim(n), qr(n), qi(n)

! Local variables
    real(dp) :: ar(4), ai(4), br(4), bi(4)
    integer :: lb, q

    do lb = 1, n, 4
      ar = pr(lb:lb + 3)
      ai = pim(lb:lb + 3)
      br = qr(lb:lb + 3)
      bi = qi(lb:lb + 3)
      if (grad) then
        do q = 1, nq
          ar = ar + wq(q, 1)*mv(lb:lb + 3, q)
          ai = ai + wq(q, 2)*mv(lb:lb + 3, q)
          br = br + wq(q, 3)*mv(lb:lb + 3, q)
          bi = bi + wq(q, 4)*mv(lb:lb + 3, q)
        end do
      else
        do q = 1, nq
          ar = ar + wq(q, 1)*mv(lb:lb + 3, q)
          ai = ai + wq(q, 2)*mv(lb:lb + 3, q)
        end do
      end if
      pr(lb:lb + 3) = ar
      pim(lb:lb + 3) = ai
      qr(lb:lb + 3) = br
      qi(lb:lb + 3) = bi
    end do

! Finished
    return
  end subroutine lane_sums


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
! Potentials at x (eq:cv-potl): a = int g f dS, phi = int g div f dS; grad: dphi = grad
! phi, cc = curl a; on: x on T', values NaN.

  pure subroutine pm_cnear_potentials(src, x, a, phi, dphi, cc, on)
    implicit none

! Parameters
    type(pm_cnear_src), intent(in) :: src
    real(dp), intent(in) :: x(3)
    complex(dp), intent(out) :: a(:, :), phi(:), dphi(:, :), cc(:, :)
    logical, intent(out), optional :: on

! Local variables
    ! Nearest point u0 (Newton) and the frame there.
    real(dp) :: u0(2), up(2), du(2), y(3), j1(3), j2(3), d0(3), dv(3), b1, b2, w2
    real(dp) :: g11, g12, g22, det, l11, l21, l22, al, be, ga
    integer :: nh
    logical :: restart
    ! Size of the series, image triangle T*, forms and static moments.
    real(dp), parameter :: corner(2, 3) = reshape([0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, &
         0.0_dp, 1.0_dp], [2, 3])
    real(dp) :: rho1, rho2, rr(2), pv(2, 3), md(0:gmax, 0:gmax, 0:nd)
    real(dp) :: c3(0:3), r1(0:fmax, 0:4), hf(0:fmax, nform)
    ! Add-back.
    real(dp) :: t(0:fmax), abt(0:wtop, 0:wtop, ngroup), ab(nm, ngroup), ct(nm, nm)
    real(dp) :: pmr(nm, ngroup), detl
    complex(dp) :: fac(ngroup)
    integer :: grp, deg, dw, ngr, nt, nw
    ! Remainder: chunks of nrc points.
    real(dp) :: r(nrc), er(nrc), ei(nrc), r02, i1, i2, c3v, c4v, g1, g2, kpr, kpi, wgt
    real(dp) :: p3(nrc, 0:4), p4(nrc, 0:2), ip(nrc, -1:6), tv(nrc, ngroup), wq(nrc, 4)
    integer :: q1, nq
    ! Remainder of a rotated source: exact sums, monomials of rho.
    real(dp) :: gq(nrc, 2), kq(nrc, 6), xr(pm_max_bf, 10), xi(pm_max_bf, 10)
    real(dp) :: ar(4), ai(4), br(4), bi(4), mqv(nch, nm), ru(nch), rv(nch)
    complex(dp) :: vd, kap
    integer :: nq4, q0, nb, lb, iq, nv4
    logical :: cx
    ! Moments of the monomials: g (pm), g'/R (qm).
    real(dp) :: pr(nm + 2), pim(nm + 2), qr(nm + 2), qi(nm + 2)
    complex(dp) :: pm(nm), qm(nm)
    ! All phases.
    complex(dp) :: ik
    real(dp) :: e
    integer :: it, i, j, l, m, n, q, ia, ib, id

    if (present(on)) on = .false.
    if (src%plain) then
      call graded_potentials(src, x, a, phi, dphi, cc, on)
      return
    end if
    ik = cmplx(0.0_dp, 1.0_dp, dp)*src%k
    ! Nearest point: flat projection, then Newton steps (eq:cv-newton).
    dv = x - src%c(:, 1)
    b1 = dot_product(src%e(:, 1), dv)
    b2 = dot_product(src%e(:, 2), dv)
    u0 = [src%gi(1)*b1 + src%gi(2)*b2, src%gi(2)*b1 + src%gi(3)*b2]
    ! Metric not positive definite: at the start, restart once from the start clamped to
    ! T'; at a step, halve the step (at most newton_halve times).
    it = 0
    nh = 0
    up = u0
    du = 0
    restart = .false.
    do while (it.le.newton)
      y = src%c(:, 1) + u0(1)*(src%c(:, 2) + u0(1)*src%c(:, 4) + u0(2)*src%c(:, 5)) + &
           u0(2)*(src%c(:, 3) + u0(2)*src%c(:, 6))
      j1 = src%c(:, 2) + 2*u0(1)*src%c(:, 4) + u0(2)*src%c(:, 5)
      j2 = src%c(:, 3) + u0(1)*src%c(:, 5) + 2*u0(2)*src%c(:, 6)
      d0 = y - x
      g11 = dot_product(j1, j1) + dot_product(d0, src%h(:, 1))
      g12 = dot_product(j1, j2) + dot_product(d0, src%h(:, 2))
      g22 = dot_product(j2, j2) + dot_product(d0, src%h(:, 3))
      det = g11*g22 - g12*g12
      if (.not.(g11.gt.0 .and. det.gt.0)) then
        if (it.eq.0 .and. .not.restart) then
          restart = .true.
          u0 = max(u0, 0.0_dp)
          if (u0(1) + u0(2).gt.1) u0 = u0/(u0(1) + u0(2))
          cycle
        end if
        if (it.eq.0 .or. nh.ge.newton_halve) then
          call graded_potentials(src, x, a, phi, dphi, cc, on)
          return
        end if
        nh = nh + 1
        du = du/2
        u0 = up + du
        cycle
      end if
      if (it.lt.newton) then
        b1 = dot_product(j1, d0)
        b2 = dot_product(j2, d0)
        up = u0
        du = -[g22*b1 - g12*b2, g11*b2 - g12*b1]/det
        u0 = u0 + du
      end if
      it = it + 1
    end do
    w2 = dot_product(d0, d0)
    ! Point on T': no value (NaN).
    if (w2.le.on_tol**2*max(g11, g22) .and. &
         min(u0(1), u0(2), 1 - u0(1) - u0(2)).ge.-on_tol) then
      if (present(on)) on = .true.
      a(:, 1:src%nbf) = ieee_value(0.0_dp, ieee_quiet_nan)
      phi(1:src%nbf) = ieee_value(0.0_dp, ieee_quiet_nan)
      dphi(:, 1:src%nbf) = ieee_value(0.0_dp, ieee_quiet_nan)
      cc(:, 1:src%nbf) = ieee_value(0.0_dp, ieee_quiet_nan)
      return
    end if
    ! Cholesky factor (eq:cv-chol): s = L^T rho; rho1 = al s1 + be s2, rho2 = ga s2.
    l11 = sqrt(g11)
    l21 = g12/l11
    l22 = sqrt(g22 - l21*l21)
    al = 1/l11
    be = -l21/(l11*l22)
    ga = 1/l22
    ! Size of the series on T' (a foot off the stationary point counts too).
    e = 0
    do i = 0, series_grid
      do j = 0, series_grid - i
        rho1 = real(i, dp)/series_grid - u0(1)
        rho2 = real(j, dp)/series_grid - u0(2)
        dv = d0 + rho1*(j1 + rho1*src%h(:, 1)/2 + rho2*src%h(:, 2)) + &
             rho2*(j2 + rho2*src%h(:, 3)/2)
        e = max(e, abs(dot_product(dv, dv)/(w2 + (l11*rho1 + l21*rho2)**2 + &
             (l22*rho2)**2) - 1))
        if (.not.src%rot) cycle
        up = [rho1, rho2]
        e = max(e, series_max/rot_max*abs(sq_jd(j1 + matmul(src%h(:, 1:2), up), &
             j2 + matmul(src%h(:, 2:3), up))/sq_jd(j1, j2) - 1))
      end do
    end do
    if (e.gt.series_max .or. e*(g11 + g22)**2.gt.series_thin*det) then
      call graded_potentials(src, x, a, phi, dphi, cc, on)
      return
    end if
    ! Image triangle T*.
    do l = 1, 3
      rr = corner(:, l) - u0
      pv(:, l) = [l11*rr(1) + l21*rr(2), l22*rr(2)]
    end do
    call pm_cnear_static(pv, sqrt(w2), src%lo, src%hi, md)

    ! Forms c3^i c4^l in s; r1(:, n) = rho1^n.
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
    hf(0, fid(0, 0)) = 1
    do j = 0, 3
      hf(j:3, fid(1, 0)) = hf(j:3, fid(1, 0)) + c3(j)*ga**j*r1(0:3 - j, 3 - j)
    end do
    do j = 0, 4
      hf(j:4, fid(0, 1)) = hf(j:4, fid(0, 1)) + src%c4(j)*ga**j*r1(0:4 - j, 4 - j)
    end do
    call fmul(hf(:, fid(1, 0)), 3, hf(:, fid(1, 0)), 3, hf(:, fid(2, 0)))
    if (src%grad .or. src%lv.eq.0) then
      call fmul(hf(:, fid(2, 0)), 6, hf(:, fid(1, 0)), 3, hf(:, fid(3, 0)))
      call fmul(hf(:, fid(1, 0)), 3, hf(:, fid(0, 1)), 4, hf(:, fid(1, 1)))
    end if
    if (src%grad .and. src%lv.eq.0) then
      call fmul(hf(:, fid(3, 0)), 9, hf(:, fid(1, 0)), 3, hf(:, fid(4, 0)))
      call fmul(hf(:, fid(0, 1)), 4, hf(:, fid(0, 1)), 4, hf(:, fid(0, 2)))
      call fmul(hf(:, fid(2, 0)), 6, hf(:, fid(0, 1)), 4, hf(:, fid(2, 1)))
    end if

    ! Add-back (eq:cv-add): ab(m, group) = int s1^a s2^b T ds / det L; lanes over a.
    ngr = merge(ngroup, ngroup_g, src%grad)
    nt = merge(tnt(src%lv), tng(src%lv), src%grad)
    abt = 0
    do it = 1, nt
      i = tset(it, src%lv)
      grp = tg(i)
      id = (td(i) + id_off)/2
      deg = 3*ti(i) + 4*tl(i)
      t = tc(i)*hf(:, fid(ti(i), tl(i)))
      dw = merge(src%dg, src%dk, grp.le.ngroup_g)
      do ib = 0, dw
        do ia = 0, dw - ib, 4
          ar = abt(ia:ia + 3, ib, grp)
          do j = 0, deg
            ar = ar + t(j)*md(deg - j + ia:deg - j + ia + 3, ib + j, id)
          end do
          abt(ia:ia + 3, ib, grp) = ar
        end do
      end do
    end do
    do grp = 1, ngr
      dw = merge(src%dg, src%dk, grp.le.ngroup_g)
      do ia = 0, dw
        do ib = 0, dw - ia
          ab(mi(ia, ib), grp) = abt(ia, ib, grp)
        end do
      end do
    end do
    ! Columns of ct: monomials of u = u0 + rho(s) (rotated: of rho) in s.
    nw = merge(src%n3, src%n1, src%grad)
    dw = merge(src%dk, src%dg, src%grad)
    ct(1:nw, 1:nw) = 0
    ct(1, 1) = 1
    do deg = 1, dw
      n = merge(deg - 1, 0, src%rot)
      do j = 0, deg
        i = deg - j
        m = mi(i, j)
        if (i.ge.1) then
          q = mi(i - 1, j)
          if (.not.src%rot) ct(1:mi(0, deg - 1), m) = u0(1)*ct(1:mi(0, deg - 1), q)
          do l = n, deg - 1
            do ib = 0, l
              e = ct(mi(l - ib, ib), q)
              ct(mi(l - ib + 1, ib), m) = ct(mi(l - ib + 1, ib), m) + al*e
              ct(mi(l - ib, ib + 1), m) = ct(mi(l - ib, ib + 1), m) + be*e
            end do
          end do
        else
          q = mi(0, j - 1)
          if (.not.src%rot) ct(1:mi(0, deg - 1), m) = u0(2)*ct(1:mi(0, deg - 1), q)
          do l = n, deg - 1
            do ib = 0, l
              ct(mi(l - ib, ib + 1), m) = ct(mi(l - ib, ib + 1), m) + &
                   ga*ct(mi(l - ib, ib), q)
            end do
          end do
        end if
      end do
    end do
    detl = l11*l22
    do grp = 1, ngr
      do deg = 0, merge(src%dg, src%dk, grp.le.ngroup_g)
        i = merge(mi(deg, 0), 1, src%rot)
        j = mi(0, deg)
        do m = mi(deg, 0), j
          pmr(m, grp) = dot_product(ct(i:j, m), ab(i:j, grp))/detl
        end do
      end do
    end do
    fac = [cmplx(1.0_dp, 0.0_dp, dp), -src%k**2/2, src%k**4/24, &
         cmplx(-1.0_dp, 0.0_dp, dp), -src%k**2/2, src%k**4/8, -src%k**6/144]
    pm(1:src%n1) = pmr(1:src%n1, 1) + fac(2)*pmr(1:src%n1, 2) + fac(3)*pmr(1:src%n1, 3)
    if (src%grad) qm(1:src%n3) = fac(4)*pmr(1:src%n3, 4) + fac(5)*pmr(1:src%n3, 5) + &
         fac(6)*pmr(1:src%n3, 6) + fac(7)*pmr(1:src%n3, 7)

    ! Remainder (kernel - T) on the fixed rule (eq:cv-pot) in chunks of nrc points: sums
    ! run over q in the same order; series terms in point lanes.
    n = 4*((merge(src%n3, src%n1, src%grad) + 3)/4)
    nv4 = 4*((src%nbf + 3)/4)
    cx = abs(aimag(src%k)).gt.0
    pr(1:n) = 0
    pim(1:n) = 0
    qr(1:n) = 0
    qi(1:n) = 0
    if (src%rot) then
      xr(1:nv4, :) = 0
      xi(1:nv4, :) = 0
    end if
    do q1 = 1, src%nr, nrc
      nq = min(nrc, src%nr - q1 + 1)
      nq4 = 4*((nq + 3)/4)
      do q = 1, nq
        r(q) = sqrt((src%yr(1, q1 + q - 1) - x(1))**2 + &
             (src%yr(2, q1 + q - 1) - x(2))**2 + (src%yr(3, q1 + q - 1) - x(3))**2)
      end do
      call pm_eik(src%k, r, nq, er, ei)
      do q = 1, nq
        rho1 = src%ur(1, q1 + q - 1) - u0(1)
        rho2 = src%ur(2, q1 + q - 1) - u0(2)
        c3v = rho1*(rho1*(c3(0)*rho1 + c3(1)*rho2) + c3(2)*rho2*rho2) + c3(3)*rho2**3
        c4v = rho1*(rho1*(rho1*(src%c4(0)*rho1 + src%c4(1)*rho2) + &
             src%c4(2)*rho2*rho2) + src%c4(3)*rho2**3) + src%c4(4)*rho2**4
        r02 = w2 + (l11*rho1 + l21*rho2)**2 + (l22*rho2)**2
        i2 = 1/r02
        ip(q, 1) = sqrt(i2)
        ip(q, 0) = r02*ip(q, 1)
        ip(q, 2) = ip(q, 1)*i2
        ip(q, 3) = ip(q, 2)*i2
        ip(q, 4) = ip(q, 3)*i2
        ip(q, 5) = ip(q, 4)*i2
        ip(q, 6) = ip(q, 5)*i2
        ip(q, -1) = r02*ip(q, 0)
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
      do it = 1, nt
        i = tset(it, src%lv)
        grp = tg(i)
        ia = ti(i)
        ib = tl(i)
        id = (1 - td(i))/2
        do q = 1, nq
          tv(q, grp) = tv(q, grp) + tc(i)*p3(q, ia)*p4(q, ib)*ip(q, id)
        end do
      end do
      do q = 1, nq
        wgt = src%wr(q1 + q - 1)
        i1 = 1/r(q)
        g1 = er(q)*i1
        g2 = ei(q)*i1
        if (src%rot) then
          ! Series weights wq for the monomials of rho; kernel gq, kappa D kq for bx.
          wq(q, 1) = -wgt*(tv(q, 1) + real(fac(2))*tv(q, 2) + real(fac(3))*tv(q, 3))
          wq(q, 2) = -wgt*(aimag(fac(2))*tv(q, 2) + aimag(fac(3))*tv(q, 3))
          gq(q, 1) = wgt*g1
          gq(q, 2) = wgt*g2
          if (src%grad) then
            vd = -wgt*(fac(4)*tv(q, 4) + fac(5)*tv(q, 5) + fac(6)*tv(q, 6) + &
                 fac(7)*tv(q, 7))
            wq(q, 3) = real(vd)
            wq(q, 4) = aimag(vd)
            kap = -(ik*r(q) - 1)*cmplx(gq(q, 1), gq(q, 2), dp)*i1*i1
            kq(q, 1:3) = real(kap)*(src%yr(:, q1 + q - 1) - x)
            kq(q, 4:6) = aimag(kap)*(src%yr(:, q1 + q - 1) - x)
          end if
          cycle
        end if
        ! Weights wq of (kernel - T) for the monomials of u.
        wq(q, 1) = wgt*(g1 - tv(q, 1) - real(fac(2))*tv(q, 2) - real(fac(3))*tv(q, 3))
        wq(q, 2) = wgt*(g2 - aimag(fac(2))*tv(q, 2) - aimag(fac(3))*tv(q, 3))
      end do
      if (.not.src%rot) then
        if (src%grad) then
          ! wq (3:4): (ik r - 1) g/r^2 - T'.
          do q = 1, nq
            i1 = 1/r(q)
            wgt = src%wr(q1 + q - 1)
            g1 = er(q)*i1*i1*i1
            g2 = ei(q)*i1*i1*i1
            kpr = real(ik)*r(q) - 1
            kpi = aimag(ik)*r(q)
            wq(q, 3) = wgt*(kpr*g1 - kpi*g2 + tv(q, 4) - real(fac(5))*tv(q, 5) - &
                 real(fac(6))*tv(q, 6) - real(fac(7))*tv(q, 7))
            wq(q, 4) = wgt*(kpr*g2 + kpi*g1 - aimag(fac(5))*tv(q, 5) - &
                 aimag(fac(6))*tv(q, 6) - aimag(fac(7))*tv(q, 7))
          end do
        end if
        call lane_sums(nq, n, src%grad, wq, src%mv(:, q1:q1 + nq - 1), pr, pim, qr, qi)
        cycle
      end if
      ! Exact sums xr + i xi (lane, comp).
      do lb = 1, nv4, 4
        do i = 1, 4
          ar = xr(lb:lb + 3, i)
          ai = xi(lb:lb + 3, i)
          do q = 1, nq
            ar = ar + gq(q, 1)*src%bx(lb:lb + 3, i, q1 + q - 1)
            ai = ai + gq(q, 2)*src%bx(lb:lb + 3, i, q1 + q - 1)
          end do
          xr(lb:lb + 3, i) = ar
          xi(lb:lb + 3, i) = ai
        end do
        if (.not.src%grad) cycle
        do i = 1, 3
          j = 1 + mod(i, 3)
          l = 1 + mod(j, 3)
          ar = xr(lb:lb + 3, 4 + i)
          ai = xi(lb:lb + 3, 4 + i)
          br = xr(lb:lb + 3, 7 + i)
          bi = xi(lb:lb + 3, 7 + i)
          do q = 1, nq
            iq = q1 + q - 1
            ar = ar + kq(q, i)*src%bx(lb:lb + 3, 4, iq)
            ai = ai + kq(q, 3 + i)*src%bx(lb:lb + 3, 4, iq)
            br = br + kq(q, j)*src%bx(lb:lb + 3, l, iq) - &
                 kq(q, l)*src%bx(lb:lb + 3, j, iq)
            bi = bi + kq(q, 3 + j)*src%bx(lb:lb + 3, l, iq) - &
                 kq(q, 3 + l)*src%bx(lb:lb + 3, j, iq)
          end do
          xr(lb:lb + 3, 4 + i) = ar
          xi(lb:lb + 3, 4 + i) = ai
          xr(lb:lb + 3, 7 + i) = br
          xi(lb:lb + 3, 7 + i) = bi
        end do
      end do
      ! Monomials of rho in blocks of nch points; series imaginary parts zero for real k.
      wq(nq + 1:nq4, :) = 0
      do q0 = 1, nq, nch
        nb = min(nch, nq4 - q0 + 1)
        do q = 1, nb
          i = q1 - 1 + min(q0 + q - 1, nq)
          ru(q) = src%ur(1, i) - u0(1)
          rv(q) = src%ur(2, i) - u0(2)
        end do
        mqv(1:nb, 1) = 1
        do deg = 1, dw
          i = mi(deg, 0)
          j = mi(deg - 1, 0)
          do l = 0, deg - 1
            mqv(1:nb, i + l) = ru(1:nb)*mqv(1:nb, j + l)
          end do
          mqv(1:nb, i + deg) = rv(1:nb)*mqv(1:nb, i - 1)
        end do
        call mdot(nb, src%n1, mqv, wq(q0:, 1), pr)
        if (cx) call mdot(nb, src%n1, mqv, wq(q0:, 2), pim)
        if (src%grad) then
          call mdot(nb, src%n3, mqv, wq(q0:, 3), qr)
          if (cx) call mdot(nb, src%n3, mqv, wq(q0:, 4), qi)
        end if
      end do
    end do
    pm(1:src%n1) = pm(1:src%n1) + cmplx(pr(1:src%n1), pim(1:src%n1), dp)
    if (src%grad) qm(1:src%n3) = qm(1:src%n3) + cmplx(qr(1:src%n3), qi(1:src%n3), dp)
    if (src%rot) then
      call rot_potentials(src, u0, j1, j2, d0, pm, qm, xr, xi, a, phi, dphi, cc)
      return
    end if

    call moment_potentials(src, x, pm, qm, a, phi, dphi, cc)

! Finished
    return
  end subroutine pm_cnear_potentials


!=========================================================================================
! Potentials from the moments pm (g) and qm (g'/R) of the monomials of u, times 4 pi.

  pure subroutine moment_potentials(src, x, pm, qm, a, phi, dphi, cc)
    implicit none

! Parameters
    type(pm_cnear_src), intent(in) :: src
    real(dp), intent(in) :: x(3)
    complex(dp), intent(in) :: pm(:), qm(:)
    complex(dp), intent(out) :: a(:, :), phi(:), dphi(:, :), cc(:, :)

! Local variables
    complex(dp) :: f(3), fd, yf(3), yd(3)
    real(dp) :: t1r(pm_max_bf, 4), t1i(pm_max_bf, 4), t2r(pm_max_bf, 4), t2i(pm_max_bf, 4)
    real(dp) :: t3r(pm_max_bf, 6), t3i(pm_max_bf, 6)
    integer :: ib, nv4

    nv4 = 4*((src%nbf + 3)/4)
    ! Potentials; grad g = -kappa D, D = y - x (eq:cv-grad).  Sums in function lanes.
    call wsum(nv4, 4, src%n1, src%wf, pm, t1r, t1i)
    if (src%grad) then
      call wsum(nv4, 4, src%n1, src%wf, qm, t2r, t2i)
      call wsum(nv4, 6, src%n3, src%wy, qm, t3r, t3i)
    end if
    do ib = 1, src%nbf
      a(:, ib) = cmplx(t1r(ib, 1:3), t1i(ib, 1:3), dp)/pi4
      phi(ib) = cmplx(t1r(ib, 4), t1i(ib, 4), dp)/pi4
      if (src%grad) then
        f = cmplx(t2r(ib, 1:3), t2i(ib, 1:3), dp)
        fd = cmplx(t2r(ib, 4), t2i(ib, 4), dp)
        yf = cmplx(t3r(ib, 1:3), t3i(ib, 1:3), dp)
        yd = cmplx(t3r(ib, 4:6), t3i(ib, 4:6), dp)
        dphi(:, ib) = -(yd - x*fd)/pi4
        cc(1, ib) = -(yf(1) - (x(2)*f(3) - x(3)*f(2)))/pi4
        cc(2, ib) = -(yf(2) - (x(3)*f(1) - x(1)*f(3)))/pi4
        cc(3, ib) = -(yf(3) - (x(1)*f(2) - x(2)*f(1)))/pi4
      end if
    end do

! Finished
    return
  end subroutine moment_potentials


!=========================================================================================
! |a x b|^2.

  pure real(dp) function sq_jd(a, b)
    implicit none

! Parameters
    real(dp), intent(in) :: a(3), b(3)

    sq_jd = dot_product(a, a)*dot_product(b, b) - dot_product(a, b)**2

! Finished
    return
  end function sq_jd


!=========================================================================================
! Potentials at x by a plain rule: T' split at its point u0 nearest to x, sinh maps of the
! edge parameter and of the ray, ng x ng points per part.  Any map with jd > 0 on T'.

  pure subroutine graded_potentials(src, x, a, phi, dphi, cc, on)
    implicit none

! Parameters
    type(pm_cnear_src), intent(in) :: src
    real(dp), intent(in) :: x(3)
    complex(dp), intent(out) :: a(:, :), phi(:), dphi(:, :), cc(:, :)
    logical, intent(inout), optional :: on

! Local variables
    integer, parameter :: mb = pm_max_bf, mg = pm_gauss_max_n
    real(dp), parameter :: vt(2, 4) = reshape([0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, &
         1.0_dp, 0.0_dp, 0.0_dp], [2, 4])
    real(dp) :: g(mg), gw(mg), h, u0(2), va(2), ve(2), j1(3), j2(3), ta(3), te(3)
    real(dp) :: el, t0, b, b0, b1, t, wt, det, ry(2), s, r, sr(mb, 10)
    real(dp) :: si(mb, 10), w(mb, 4), wx(mb, 3), rq(mg), er(mg), ei(mg), gr, gi
    real(dp) :: uy(2, mg), dy(3, mg), wq(nrc, 4), mv(nmp, mg), pu(0:wmax), pv(0:wmax)
    real(dp) :: pr(nm + 2), pim(nm + 2), qr(nm + 2), qi(nm + 2)
    complex(dp) :: c, kp
    integer :: l, i, j, ia, ib, m, n, nv, st

    call pm_cnear_tri_dist(src%c, x, h, u0)
    if (h.le.on_tol*norm2(src%e)) then
      if (present(on)) on = .true.
      a(:, 1:src%nbf) = ieee_value(0.0_dp, ieee_quiet_nan)
      phi(1:src%nbf) = ieee_value(0.0_dp, ieee_quiet_nan)
      dphi(:, 1:src%nbf) = ieee_value(0.0_dp, ieee_quiet_nan)
      cc(:, 1:src%nbf) = ieee_value(0.0_dp, ieee_quiet_nan)
      return
    end if
    nv = 4*((src%nbf + 3)/4)
    call pm_gauss_1d(src%ng, g, gw, st)
    j1 = src%c(:, 2) + 2*u0(1)*src%c(:, 4) + u0(2)*src%c(:, 5)
    j2 = src%c(:, 3) + u0(1)*src%c(:, 5) + 2*u0(2)*src%c(:, 6)
    sr(1:nv, :) = 0
    si(1:nv, :) = 0
    n = 4*((merge(src%n3, src%n1, src%grad) + 3)/4)
    pr(1:n) = 0
    pim(1:n) = 0
    qr(1:n) = 0
    qi(1:n) = 0
    do l = 1, 3
      va = vt(:, l) - u0
      ve = vt(:, l + 1) - vt(:, l)
      det = va(1)*ve(2) - va(2)*ve(1)
      if (det.le.1.0e-12_dp) cycle
      ! Edge parameter t: foot t0 of y(u0) in the tangent plane at u0, singular point at
      ! distance b of x (offset h) from the edge.
      ta = j1*va(1) + j2*va(2)
      te = j1*ve(1) + j2*ve(2)
      el = dot_product(te, te)
      t0 = -dot_product(ta, te)/el
      b = sqrt(max((dot_product(ta, ta) + h*h)/el - t0*t0, 1.0e-20_dp))
      b0 = asinh(-t0/b)
      b1 = asinh((1 - t0)/b) - b0
      do i = 1, src%ng
        s = b0 + b1*g(i)
        t = t0 + b*sinh(s)
        ry = va + t*ve
        r = h/norm2(ta + t*te)
        wt = det*b1*gw(i)*b*cosh(s)
        s = asinh(1/r)
        do j = 1, src%ng
          t = r*sinh(s*g(j))
          uy(:, j) = u0 + t*ry
          wq(j, 1) = wt*gw(j)*s*r*cosh(s*g(j))*t
          dy(:, j) = src%c(:, 1) + uy(1, j)*(src%c(:, 2) + uy(1, j)*src%c(:, 4) + &
               uy(2, j)*src%c(:, 5)) + uy(2, j)*(src%c(:, 3) + uy(2, j)*src%c(:, 6)) - x
          rq(j) = norm2(dy(:, j))
        end do
        call pm_eik(src%k, rq, src%ng, er, ei)
        do j = 1, src%ng
          c = wq(j, 1)*cmplx(er(j), ei(j), dp)/rq(j)
          kp = c*(cmplx(0.0_dp, 1.0_dp, dp)*src%k*rq(j) - 1)/rq(j)**2
          wq(j, :) = [real(c), aimag(c), real(kp), aimag(kp)]
        end do
        if (.not.src%rot) then
          ! Moments of the monomials of u.
          do j = 1, src%ng
            pu(0) = 1
            pv(0) = 1
            do ia = 1, src%dk
              pu(ia) = pu(ia - 1)*uy(1, j)
              pv(ia) = pv(ia - 1)*uy(2, j)
            end do
            do ib = 0, src%dk
              do ia = 0, src%dk - ib
                mv(mi(ia, ib), j) = pu(ia)*pv(ib)
              end do
            end do
            mv(src%n3 + 1:, j) = 0
          end do
          call lane_sums(src%ng, n, src%grad, wq, mv(:, 1:src%ng), pr, pim, qr, qi)
          cycle
        end if
        do j = 1, src%ng
          call pm_crot_weights(src%c, src%p, nv, src%fm, uy(:, j), w)
          sr(1:nv, 1:4) = sr(1:nv, 1:4) + wq(j, 1)*w(1:nv, :)
          si(1:nv, 1:4) = si(1:nv, 1:4) + wq(j, 2)*w(1:nv, :)
          if (.not.src%grad) cycle
          gr = -wq(j, 3)
          gi = -wq(j, 4)
          do m = 1, 3
            wx(1:nv, m) = dy(mod(m, 3) + 1, j)*w(1:nv, mod(m + 1, 3) + 1) - &
                 dy(mod(m + 1, 3) + 1, j)*w(1:nv, mod(m, 3) + 1)
            sr(1:nv, 4 + m) = sr(1:nv, 4 + m) + gr*dy(m, j)*w(1:nv, 4)
            si(1:nv, 4 + m) = si(1:nv, 4 + m) + gi*dy(m, j)*w(1:nv, 4)
          end do
          sr(1:nv, 8:10) = sr(1:nv, 8:10) + gr*wx(1:nv, :)
          si(1:nv, 8:10) = si(1:nv, 8:10) + gi*wx(1:nv, :)
        end do
      end do
    end do
    if (.not.src%rot) then
      call moment_potentials(src, x, cmplx(pr, pim, dp), cmplx(qr, qi, dp), a, &
           phi, dphi, cc)
      return
    end if
    do ib = 1, src%nbf
      a(:, ib) = cmplx(sr(ib, 1:3), si(ib, 1:3), dp)/pi4
      phi(ib) = cmplx(sr(ib, 4), si(ib, 4), dp)/pi4
      if (.not.src%grad) cycle
      dphi(:, ib) = cmplx(sr(ib, 5:7), si(ib, 5:7), dp)/pi4
      cc(:, ib) = cmplx(sr(ib, 8:10), si(ib, 8:10), dp)/pi4
    end do

! Finished
    return
  end subroutine graded_potentials


!=========================================================================================
! Rotated source (eq:cv-rott): a, phi, dphi, cc from the moments pm (g) and qm (g'/R) of
! the monomials of rho = u - u0 and the exact sums xr + i xi; frame j1, j2, d0 = y0 - x.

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
    real(dp) :: invt(n4), pu(0:3), pv(0:3), jl(4, 3, 2), gq2(4, 6), ql(4, 10), pq(4, n6)
    real(dp) :: pl(8, n6), gl(4, n6), dl6(4, 6), ar(8, mf, 3), ai(8, mf, 3)
    real(dp) :: sr(4, mf, 2), si(4, mf, 2), qr(4, nm), qi(4, nm), e
    real(dp) :: vr(pm_max_bf, nc), vi(pm_max_bf, nc)
    complex(dp) :: p1(nm), p2(nm), qq(nm, 3), tb(2*nc, mf), tu(2*nc, mf), val(nc)
    integer :: p, m, ic, c, i, j, l, ia, ib, ja, jb, ncomp, f, nt, nv4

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
    ! 1 / jd = (1 + dl)^(-1/2) / sqrt(det0) to degree rot_t + 1; invt to degree rot_t.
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
    ! Lanes: jl (ic, :, c) = jp (:, ic, c); pl (ic + 4 (c - 1), :) = q_c / jd, gl (i, :) =
    ! g_i / jd.
    jl = 0
    gq2 = 0
    do ic = 1, 3
      jl(ic, 1:3, 1) = jp(:, ic, 1)
      jl(ic, 1:3, 2) = jp(:, ic, 2)
      gq2(ic, :) = g(:, ic)
    end do
    pl = 0
    gl = 0
    do c = 1, 2
      ql = 0
      call pacl(g(:, c), 2, jl(:, :, 2), 1, 3, 1.0_dp, ql)
      call pacl(g(:, c + 1), 2, jl(:, :, 1), 1, 3, -1.0_dp, ql)
      pq = 0
      call pacl(invt, rot_t, ql, 3, rot_d, 1.0_dp, pq)
      pl(4*c - 3:4*c, :) = pq
    end do
    call pacl(inv, rot_t + 1, gq2, 2, rot_d, 1.0_dp, gl)

    ! tb (c + 2 (comp - 1), f): comp (a 1:3, phi 4, dphi 5:7, cc 8:10) of rho^f in fh_c.
    ncomp = merge(nc, 4, src%grad)
    call adj(pl, 8, rot_d, pm, p, ar(:, :, 1), ai(:, :, 1))
    call shift(pm, src%dg, p1, p2)
    call adj(gl, 4, rot_d, p1, p, sr(:, :, 1), si(:, :, 1))
    call adj(gl, 4, rot_d, p2, p, sr(:, :, 2), si(:, :, 2))
    do f = 1, m
      do ic = 1, 3
        do c = 1, 2
          tb(c + 2*(ic - 1), f) = cmplx(ar(ic + 4*(c - 1), f, 1), &
               ai(ic + 4*(c - 1), f, 1), dp)
        end do
      end do
      tb(7, f) = cmplx(-sr(2, f, 1) + sr(1, f, 2), -si(2, f, 1) + si(1, f, 2), dp)
      tb(8, f) = cmplx(-sr(3, f, 1) + sr(2, f, 2), -si(3, f, 1) + si(2, f, 2), dp)
    end do
    if (src%grad) then
      ! D = y - x = d0 + J rho + H rho rho / 2; qq = moments of D g'/R.
      dl6 = 0
      do ic = 1, 3
        dl6(ic, :) = [d0(ic), j1(ic), j2(ic), src%h(ic, 1)/2, src%h(ic, 2), &
             src%h(ic, 3)/2]
      end do
      call adj(dl6, 4, 2, qm, src%dg, qr, qi)
      do ic = 1, 3
        qq(1:src%n1, ic) = cmplx(qr(ic, 1:src%n1), qi(ic, 1:src%n1), dp)
        call adj(pl, 8, rot_d, qq(:, ic), p, ar(:, :, ic), ai(:, :, ic))
      end do
      do i = 1, 3
        j = 1 + mod(i, 3)
        l = 1 + mod(j, 3)
        call shift(qq(:, i), src%dg, p1, p2)
        call adj(gl, 4, rot_d, p1, p, sr(:, :, 1), si(:, :, 1))
        call adj(gl, 4, rot_d, p2, p, sr(:, :, 2), si(:, :, 2))
        do f = 1, m
          do c = 1, 2
            tb(c + 2*(6 + i), f) = cmplx(-ar(l + 4*(c - 1), f, j) + &
                 ar(j + 4*(c - 1), f, l), -ai(l + 4*(c - 1), f, j) + &
                 ai(j + 4*(c - 1), f, l), dp)
          end do
          tb(7 + 2*i, f) = cmplx(sr(2, f, 1) - sr(1, f, 2), si(2, f, 1) - si(1, f, 2), &
               dp)
          tb(8 + 2*i, f) = cmplx(sr(3, f, 1) - sr(2, f, 2), si(3, f, 1) - si(2, f, 2), &
               dp)
        end do
      end do
    end if
    ! tu (u^a v^b) = sum C(a, i) C(b, j) u0^(a - i, b - j) tb (u = u0 + rho).
    pu(0) = 1
    pv(0) = 1
    do i = 1, p
      pu(i) = pu(i - 1)*u(1)
      pv(i) = pv(i - 1)*u(2)
    end do
    nt = 2*ncomp
    tu(1:nt, 1:m) = 0
    do ia = 0, p
      do ib = 0, p - ia
        do ja = 0, ia
          do jb = 0, ib
            e = choose(ja, ia)*choose(jb, ib)*pu(ia - ja)*pv(ib - jb)
            tu(1:nt, mi(ia, ib)) = tu(1:nt, mi(ia, ib)) + e*tb(1:nt, mi(ja, jb))
          end do
        end do
      end do
    end do
    ! v (lane, comp) = x + sum_f,c fm (lane, f, c) tu.
    nv4 = 4*((src%nbf + 3)/4)
    vr(1:nv4, 1:ncomp) = xr(1:nv4, 1:ncomp)
    vi(1:nv4, 1:ncomp) = xi(1:nv4, 1:ncomp)
    do f = 1, m
      do c = 1, 2
        do i = 1, ncomp
          e = real(tu(c + 2*(i - 1), f))
          vr(1:nv4, i) = vr(1:nv4, i) + e*src%fm(1:nv4, f, c)
          e = aimag(tu(c + 2*(i - 1), f))
          vi(1:nv4, i) = vi(1:nv4, i) + e*src%fm(1:nv4, f, c)
        end do
      end do
    end do
    do ib = 1, src%nbf
      val(1:ncomp) = cmplx(vr(ib, 1:ncomp), vi(ib, 1:ncomp), dp)/pi4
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
! Moments of derivatives (a + b <= d): p1 = a mo (a - 1, b), p2 = b mo (a, b - 1).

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
