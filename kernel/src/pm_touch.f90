! Galerkin moments of touching pairs (self, common edge, common vertex), kernel
! g = e^(ikR)/(4 pi R).
!   Pyramid maps x - y = t zp, zp on a face of the pair: the Jacobian cancels 1/R and
!     (x - y).n'/R^3; radial t integrals exact via Legendre moments of e^(i kap t).
!   Face levels: panelled Gauss-Legendre, sinh-mapped about the closest approach of the
!     face to 0, split at kinks (where the closest point one level below changes edge).
!   Inner level: shapes exact against kernel moments.

module pm_touch
! Constants
  use pm_kinds, only: dp, pi4
! Interfaces
  use pm_quadrature, only: pm_sinh_rule, pm_sinh_interval
  use pm_tables, only: tch_nl, tch_nd, tch_ga, tch_gc, tch_start, tch_bq, tch_tp, &
       tch_wq, tch_mp, tch_ntay, tch_ta, tch_tu
  use pm_shapes, only: pm_shape_nodes, pm_max_shapes
  use pm_geom, only: cross3
  use pm_far, only: pm_eik

  implicit none

! Private by default.
  private

! Public entities.
  public :: pm_touch_tri
  public :: pm_touch_edge

! Constant definitions
! Max base order, oscillation points per panel, level points (five pieces, halved), inner
! strip points.
  integer, parameter :: max_order = 32
  integer, parameter :: max_extra = 16
  integer, parameter :: max_gauss = 10*pm_sinh_interval
  integer, parameter :: strip = 8
  integer, parameter :: max_lagrange = 7
  integer, parameter :: max_simplex = 12
  integer, parameter :: max_points = max_lagrange*max_simplex
  integer, parameter :: max_legendre = 8
  ! Taylor t-moments for real k up to kap_tay (tch_ntay terms: tail < 1e-16).
  real(dp), parameter :: kap_tay = 3.0_dp
  ! Near tests d < size/2: ties go to graded rule (sweep, segment), plain rule (patches).
  real(dp), parameter :: near_on = 0.5_dp + 1.0e-12_dp, near_off = 0.5_dp - 1.0e-12_dp
  real(dp), parameter :: min_width = 1.0e-15_dp
  real(dp), parameter :: brk_eps = 1.0e-6_dp
  real(dp), parameter :: par_eps = 1.0e-8_dp
  real(dp), parameter :: bary1(3) = [1.0_dp, 0.0_dp, 0.0_dp]
  real(dp), parameter :: bary2(3) = [0.0_dp, 1.0_dp, 0.0_dp]
  real(dp), parameter :: bary3(3) = [0.0_dp, 0.0_dp, 1.0_dp]
  real(dp), parameter :: zero3(3) = 0.0_dp
  real(dp), parameter :: one_over(3) = [1.0_dp, 0.5_dp, 1.0_dp/3]
  ! Series l0 = sum z^d/(d + 1)!, l1 = sum d z^d/(d + 2)!, z = i kap.
  real(dp), parameter :: sc0(0:16) = [ &
       1.0000000000000000e+00_dp, 5.0000000000000000e-01_dp, 1.6666666666666666e-01_dp, &
       4.1666666666666664e-02_dp, 8.3333333333333332e-03_dp, 1.3888888888888889e-03_dp, &
       1.9841269841269841e-04_dp, 2.4801587301587302e-05_dp, 2.7557319223985893e-06_dp, &
       2.7557319223985888e-07_dp, 2.5052108385441720e-08_dp, 2.0876756987868100e-09_dp, &
       1.6059043836821613e-10_dp, 1.1470745597729725e-11_dp, 7.6471637318198164e-13_dp, &
       4.7794773323873853e-14_dp, 2.8114572543455206e-15_dp]
  real(dp), parameter :: sc1(0:16) = [ &
       0.0000000000000000e+00_dp, 1.6666666666666666e-01_dp, 8.3333333333333329e-02_dp, &
       2.5000000000000001e-02_dp, 5.5555555555555558e-03_dp, 9.9206349206349201e-04_dp, &
       1.4880952380952382e-04_dp, 1.9290123456790123e-05_dp, 2.2045855379188711e-06_dp, &
       2.2546897546897547e-07_dp, 2.0876756987868100e-08_dp, 1.7664948220503776e-09_dp, &
       1.3764894717275670e-10_dp, 9.9413128513657610e-12_dp, 6.6912682653423392e-13_dp, &
       4.2171858815182813e-14_dp, 2.4990731149737960e-15_dp]

! Type definitions
  type pair_tables
    ! Order p, m shapes, nl Lagrange nodes in t, np tensor points, Legendre degree nd,
    ! base orders n, nmid (middle levels), max nj extra oscillation points; table t.
    integer :: p, m, nl, np, nd, n, nmid, nj, t
    ! Shape exponents at local vertices of x, y; Lagrange node per point.
    integer :: lx(3, pm_max_shapes), ly(3, pm_max_shapes), mp(max_points)
    ! Tensor points: local barycentrics bq = (1 - t) mu, tp = t, weight wq of mu.
    real(dp) :: bq(3, max_points), tp(max_points), wq(max_points)
    ! A, C kernel t-weights per Legendre degree and Lagrange node.
    real(dp) :: ga(0:max_legendre, max_lagrange), gc(0:max_legendre, max_lagrange)
    ! Unit normal n' of ps; k = kr + i ki; |k|.
    real(dp) :: nrm(3), kr, ki, ak
    complex(dp) :: k
    ! stat: k = 0; wantc: C wanted.
    logical :: stat, wantc
  end type pair_tables

  type face
    ! Face zp = z0 + o z1 + v (z3 + th z4), outer o, middle th, inner v.  Local
    ! barycentrics (1 - t) mu + t c, mu on shared simplex; alpha side (x if ax)
    ! c = ca0 + o ca1, beta side c = cb0 + o cb1 + v (cb3 + th cb4).
    logical :: ax
    ! kout: 0 none (o = 0), 2 zp = z0 + o z1 + v z3, 3 with middle level; kmid = 1 middle
    ! level; jp = 1 Jacobian v; lcol = 1 for v <= 1 - o.
    integer :: kout, kmid, jp, lcol
    real(dp), dimension(3) :: ca0, ca1, cb0, cb1, cb3, cb4, z0, z1, z3, z4
  end type face

contains

!=========================================================================================
! A_ij = int_T N_i int_T' g N_j, C_ij = int_T N_i int_T' dg/dn' N_j; T = pt, T' = ps share
! >= 1 vertex (exact equality); base order n.  C = 0 unless want_c, and for T = T'.

  pure subroutine pm_touch_tri(pt, ps, p, k, n, want_c, a, c)
    implicit none

! Parameters
    real(dp), intent(in) :: pt(3, 3), ps(3, 3)
    integer, value :: p
    complex(dp), value :: k
    integer, value :: n
    logical, value :: want_c
    complex(dp), intent(inout) :: a(:, :), c(:, :)

! Local variables
    type(pair_tables) :: cx
    type(face) :: f(4)
    complex(dp) :: acc(pm_max_shapes, pm_max_shapes), ccc(pm_max_shapes, pm_max_shapes)
    real(dp) :: e(3, 4), nv(3), a2t, a2s, dmax
    integer :: it(3), js(3), ix(3), iy(3), abc(3, pm_max_shapes), bet(3)
    integer :: nsh, nf, m, i, j, jj, st

    if (p.lt.1 .or. p.gt.3) return
    m = (p + 1)*(p + 2)/2
    nsh = 0
    dmax = 0
    do i = 1, 3
      do j = 1, 3
        dmax = max(dmax, norm2(pt(:, i) - ps(:, j)))
        if (sum(abs(pt(:, i) - ps(:, j))).le.0.0_dp .and. nsh.lt.3) then
          nsh = nsh + 1
          it(nsh) = i
          js(nsh) = j
        end if
      end do
    end do
    a(1:m, 1:m) = 0
    c(1:m, 1:m) = 0
    if (nsh.eq.0) return
    a2t = norm2(cross3(pt(:, 2) - pt(:, 1), pt(:, 3) - pt(:, 1)))
    nv = cross3(ps(:, 2) - ps(:, 1), ps(:, 3) - ps(:, 1))
    a2s = norm2(nv)
    select case (nsh)
    case (3)
      ! Self: e1, e2 from vertex 1, pt vertex order both sides.
      ix = [1, 2, 3]
      e(:, 1) = pt(:, 2) - pt(:, 1)
      e(:, 2) = pt(:, 3) - pt(:, 1)
      call setup(p, k, n, 0, 2, dmax, ix, ix, .false., cx)
      f(1) = face(.true., 0, 0, 0, 0, bary1, zero3, &
           bary2, zero3, bary3 - bary2, zero3, &
           e(:, 1), zero3, e(:, 2) - e(:, 1), zero3)
      f(2) = face(.false., 0, 0, 0, 0, bary3, zero3, &
           bary1, zero3, bary2 - bary1, zero3, &
           e(:, 2), zero3, -e(:, 1), zero3)
      f(3) = face(.true., 0, 0, 0, 0, bary2, zero3, &
           bary3, zero3, bary1 - bary3, zero3, &
           e(:, 2) - e(:, 1), zero3, -e(:, 2), zero3)
      nf = 3
    case (2)
      ! Common edge: local vertices 1, 2 shared; from vertex 1, e1 along edge, e2, e3 to
      ! opposite vertices of pt, ps.
      ix = [it(1), it(2), 6 - it(1) - it(2)]
      iy = [js(1), js(2), 6 - js(1) - js(2)]
      e(:, 1) = pt(:, ix(2)) - pt(:, ix(1))
      e(:, 2) = pt(:, ix(3)) - pt(:, ix(1))
      e(:, 3) = ps(:, iy(3)) - pt(:, ix(1))
      call setup(p, k, n, 1, 1, dmax, ix, iy, want_c, cx)
      f(1) = face(.true., 2, 0, 0, 0, bary3, bary2 - bary3, &
           bary1, zero3, bary3 - bary1, zero3, &
           e(:, 2), e(:, 1) - e(:, 2), -e(:, 3), zero3)
      f(2) = face(.false., 2, 0, 0, 1, bary3, zero3, &
           bary1, bary2 - bary1, bary3 - bary1, zero3, &
           -e(:, 3), e(:, 1), e(:, 2), zero3)
      f(3) = face(.true., 2, 0, 0, 1, bary3, zero3, &
           bary1, bary2 - bary1, bary3 - bary1, zero3, &
           e(:, 2), -e(:, 1), -e(:, 3), zero3)
      f(4) = face(.false., 2, 0, 0, 0, bary3, bary2 - bary3, &
           bary1, zero3, bary3 - bary1, zero3, &
           -e(:, 3), e(:, 3) - e(:, 1), e(:, 2), zero3)
      nf = 4
    case default
      ! Common vertex: local vertex 1 shared; edges e1, e2 of pt, e3, e4 of ps.
      ix = [it(1), mod(it(1), 3) + 1, mod(it(1) + 1, 3) + 1]
      iy = [js(1), mod(js(1), 3) + 1, mod(js(1) + 1, 3) + 1]
      e(:, 1) = pt(:, ix(2)) - pt(:, ix(1))
      e(:, 2) = pt(:, ix(3)) - pt(:, ix(1))
      e(:, 3) = ps(:, iy(2)) - pt(:, ix(1))
      e(:, 4) = ps(:, iy(3)) - pt(:, ix(1))
      call setup(p, k, n, 2, 0, dmax, ix, iy, want_c, cx)
      f(1) = face(.true., 3, 1, 1, 0, bary3, bary2 - bary3, &
           bary1, zero3, bary2 - bary1, bary3 - bary2, &
           e(:, 2), e(:, 1) - e(:, 2), -e(:, 3), e(:, 3) - e(:, 4))
      f(2) = face(.false., 3, 1, 1, 0, bary3, bary2 - bary3, &
           bary1, zero3, bary2 - bary1, bary3 - bary2, &
           -e(:, 4), e(:, 4) - e(:, 3), e(:, 1), e(:, 2) - e(:, 1))
      nf = 2
    end select
    cx%nrm = nv/a2s
    acc = 0
    ccc = 0
    do i = 1, nf
      call add_face(cx, f(i), acc, ccc)
    end do
    if (nsh.eq.3) then
      ! Shape j of ps = shape jj of pt; faces cover half of T x T, A = acc + acc^T.
      call pm_shape_nodes(p, abc, st)
      do j = 1, m
        bet(it) = abc(js, j)
        do jj = 1, m
          if (all(abc(:, jj).eq.bet)) a(1:m, j) = (acc(1:m, jj) + acc(jj, 1:m))*(a2t*a2t)
        end do
      end do
    else
      a(1:m, 1:m) = acc(1:m, 1:m)*(a2t*a2s)
      c(1:m, 1:m) = ccc(1:m, 1:m)*(a2t*a2s)
    end if

! Finished
    return
  end subroutine pm_touch_tri


!=========================================================================================
! B_ij = int_(edge l of pt) N_i int_ps g N_j, arc length, edge opposite vertex l; edge
! shares >= 1 endpoint with ps; base order n.

  pure subroutine pm_touch_edge(pt, l, ps, p, k, n, b)
    implicit none

! Parameters
    real(dp), intent(in) :: pt(3, 3)
    integer, value :: l
    real(dp), intent(in) :: ps(3, 3)
    integer, value :: p
    complex(dp), value :: k
    integer, value :: n
    complex(dp), intent(inout) :: b(:, :)

! Local variables
    type(pair_tables) :: cx
    type(face) :: f(3)
    complex(dp) :: acc(pm_max_shapes, pm_max_shapes), ccc(pm_max_shapes, pm_max_shapes)
    real(dp) :: e(3, 4), dmax
    integer :: ia, ib, ja, jb, i0, i1, j0, ix(3), iy(3), m, i, j, nf

    if (p.lt.1 .or. p.gt.3 .or. l.lt.1 .or. l.gt.3) return
    m = (p + 1)*(p + 2)/2
    ia = mod(l, 3) + 1
    ib = mod(ia, 3) + 1
    ja = 0
    jb = 0
    dmax = 0
    do j = 1, 3
      dmax = max(dmax, norm2(pt(:, ia) - ps(:, j)), norm2(pt(:, ib) - ps(:, j)))
      if (sum(abs(pt(:, ia) - ps(:, j))).le.0.0_dp) ja = j
      if (sum(abs(pt(:, ib) - ps(:, j))).le.0.0_dp) jb = j
    end do
    b(1:m, 1:m) = 0
    if (ja.eq.0 .and. jb.eq.0) return
    if (ja.gt.0 .and. jb.gt.0) then
      ! Both ends shared: from first, e1 along edge, e3 to third vertex of ps.
      ix = [ia, ib, l]
      iy = [ja, jb, 6 - ja - jb]
      e(:, 1) = pt(:, ib) - pt(:, ia)
      e(:, 3) = ps(:, iy(3)) - pt(:, ia)
      call setup(p, k, n, 0, 1, dmax, ix, iy, .false., cx)
      f(1) = face(.true., 0, 0, 0, 0, bary2, zero3, &
           bary1, zero3, bary3 - bary1, zero3, &
           e(:, 1), zero3, -e(:, 3), zero3)
      f(2) = face(.false., 0, 0, 0, 0, bary3, zero3, &
           bary1, zero3, bary2 - bary1, zero3, &
           -e(:, 3), zero3, e(:, 1), zero3)
      f(3) = face(.true., 0, 0, 0, 0, bary1, zero3, &
           bary3, zero3, bary2 - bary3, zero3, &
           -e(:, 3), zero3, e(:, 3) - e(:, 1), zero3)
      nf = 3
    else
      ! One end shared: e1 edge from it; e3, e4 edges of ps from it.
      i0 = merge(ia, ib, ja.gt.0)
      i1 = merge(ib, ia, ja.gt.0)
      j0 = max(ja, jb)
      ix = [i0, i1, l]
      iy = [j0, mod(j0, 3) + 1, mod(j0 + 1, 3) + 1]
      e(:, 1) = pt(:, i1) - pt(:, i0)
      e(:, 3) = ps(:, iy(2)) - pt(:, i0)
      e(:, 4) = ps(:, iy(3)) - pt(:, i0)
      call setup(p, k, n, 1, 0, dmax, ix, iy, .false., cx)
      f(1) = face(.true., 0, 1, 1, 0, bary2, zero3, &
           bary1, zero3, bary2 - bary1, bary3 - bary2, &
           e(:, 1), zero3, -e(:, 3), e(:, 3) - e(:, 4))
      f(2) = face(.false., 2, 0, 0, 0, bary2, bary3 - bary2, &
           bary1, zero3, bary2 - bary1, zero3, &
           -e(:, 3), e(:, 3) - e(:, 4), e(:, 1), zero3)
      nf = 2
    end if
    cx%nrm = 0
    acc = 0
    ccc = 0
    do i = 1, nf
      call add_face(cx, f(i), acc, ccc)
    end do
    b(1:m, 1:m) = acc(1:m, 1:m)*(norm2(e(:, 1))*norm2(cross3(ps(:, 2) - ps(:, 1), &
         ps(:, 3) - ps(:, 1))))

! Finished
    return
  end subroutine pm_touch_edge


!=========================================================================================
! Pair tables: orders (base n, middle nmid, max nj oscillation points for diameter dmax),
! shape exponents at local vertices ix, iy; from pm_tables: Lagrange nodes in t, Legendre
! coefficients of t^ka (1-t)^kb L_m(t) (C kernel t^(ka-1); k = 0: p+2 Gauss nodes,
! weights), tensor points on the shared simplex of dimension kb.

  pure subroutine setup(p, k, n, ka, kb, dmax, ix, iy, wantc, c)
    implicit none

! Parameters
    integer, value :: p
    complex(dp), value :: k
    integer, value :: n, ka, kb
    real(dp), value :: dmax
    integer, intent(in) :: ix(3), iy(3)
    logical, value :: wantc
    type(pair_tables), intent(out) :: c

! Local variables
    integer :: abc(3, pm_max_shapes), st, j, t, i0

    c%p = p
    c%m = (p + 1)*(p + 2)/2
    c%n = min(max(n, 1), max_order)
    c%k = k
    c%kr = real(k, dp)
    c%ki = aimag(k)
    c%ak = abs(k)
    c%stat = c%ak.le.0.0_dp
    c%wantc = wantc
    call pm_shape_nodes(p, abc, st)
    do j = 1, c%m
      c%lx(:, j) = abc(ix, j)
      c%ly(:, j) = abc(iy, j)
    end do
    c%nmid = max(2, c%n - 2)
    c%nj = min(max_extra, ceiling(0.5_dp*c%ak*dmax))
    ! Table t: case (ka, kb) (pm_tables order), order p, k = 0.
    t = 3*(2 - ka - kb) + kb + 1 + 5*(p - 1) + merge(15, 0, c%stat)
    c%t = t
    c%nl = tch_nl(t)
    c%nd = tch_nd(t)
    c%ga = tch_ga(:, :, t)
    c%gc = tch_gc(:, :, t)
    i0 = tch_start(t) - 1
    c%np = tch_start(t + 1) - tch_start(t)
    c%bq(:, 1:c%np) = tch_bq(:, i0 + 1:i0 + c%np)
    c%tp(1:c%np) = tch_tp(i0 + 1:i0 + c%np)
    c%wq(1:c%np) = tch_wq(i0 + 1:i0 + c%np)
    c%mp(1:c%np) = tch_mp(i0 + 1:i0 + c%np)
! Finished
    return
  end subroutine setup


!=========================================================================================
! Adds face f to acc (A), ccc (C): alpha-side shapes (outer o only) times inner sums
! against beta-side shapes.  o, th rules: panelled Gauss-Legendre, sinh-mapped about
! closest approach of face image to 0; if near, split at kinks (inner-ray closest point
! leaves an end).  Each piece about nearest of: that approach, kinks, min distance of
! far end v = ln (near ridge crossing far end when triangles run side by side; width =
! distance over end speed).  Inner v: beta-side shapes polynomial, exact against kernel
! v-moments on the same rule.

  pure subroutine add_face(c, f, acc, ccc)
    implicit none

! Parameters
    type(pair_tables), intent(in) :: c
    type(face), intent(in) :: f
    complex(dp), intent(inout) :: acc(pm_max_shapes, pm_max_shapes)
    complex(dp), intent(inout) :: ccc(pm_max_shapes, pm_max_shapes)

! Local variables
    real(dp) :: so(max_gauss), wo(max_gauss), sm(max_gauss), wm(max_gauss)
    real(dp) :: sv(max_gauss), wv(max_gauss), bl(3, max_points)
    real(dp) :: na(pm_max_shapes, max_points), cf(0:3, pm_max_shapes, max_points)
    real(dp) :: ca(3), cb0(3), cb3(3), pz(3), dz(3), zp(3), b0(3), b1(3)
    real(dp) :: rz(strip), zn(strip), ww(strip), vv(strip), ve(strip), brk(4), hb(4)
    real(dp) :: o, s0, v0, d, rate, ln, vs, dzn, z33, z34, te, he, re
    logical :: on
    complex(dp) :: va(pm_max_shapes, max_points), vc(pm_max_shapes, max_points)
    complex(dp) :: ma(strip, max_lagrange), mc(strip, max_lagrange)
    complex(dp) :: mv(0:3, max_lagrange), mcv(0:3, max_lagrange)
    integer :: la(3, pm_max_shapes), lb(3, pm_max_shapes)
    integer :: i, j, k0, kk, q, jj, e, ml, ns, no, nm, nk, m, npt, nb
    logical :: fixa

    m = c%m
    npt = c%np
    if (f%ax) then
      la = c%lx
      lb = c%ly
    else
      la = c%ly
      lb = c%lx
    end if

    ! Outer rule; sinh width = closest distance over its growth rate in o.
    no = 1
    so(1) = 0
    wo(1) = 1
    z33 = dot_product(f%z3, f%z3)
    z34 = dot_product(f%z3, f%z4)
    nb = 0
    select case (f%kout)
    case (2)
      call closest_patch(f%z0, f%z1, f%z3, f%lcol.eq.1, s0, v0, d, e)
      if (e.eq.2 .or. e.eq.4) then
        rate = norm2(f%z1)
      else if (e.eq.3 .and. f%lcol.eq.1) then
        rate = norm2(f%z1 - f%z3)
      else
        rate = norm2(f%z1 - dot_product(f%z1, f%z3)/z33*f%z3)
      end if
      on = d.lt.near_off*max(norm2(f%z1), norm2(f%z3))
      ! Kinks: inner-ray closest point leaves v = 0 or v = 1 - lcol o.
      if (on) then
        call add_breaks(0.0_dp, dot_product(f%z1, f%z3), dot_product(f%z0, f%z3), nb, brk)
        call add_breaks(0.0_dp, f%lcol*z33 - dot_product(f%z1, f%z3), &
             -dot_product(f%z0, f%z3) - z33, nb, brk)
      end if
      dz = f%z1 - f%lcol*f%z3
      re = max(norm2(dz), min_width*norm2(f%z1))
      te = -dot_product(f%z0 + f%z3, dz)/max(dot_product(dz, dz), tiny(1.0_dp))
      te = min(max(te, 0.0_dp), 1.0_dp)
      he = norm2(f%z0 + f%z3 + te*dz)/re
      do kk = 1, nb
        ln = 1 - f%lcol*brk(kk)
        pz = f%z0 + brk(kk)*f%z1
        hb(kk) = merge(norm2(pz + ln*f%z3)/re, huge(1.0_dp), &
             -dot_product(pz, f%z3).gt.0.5_dp*ln*z33)
      end do
      call face_rule(c, 1.0_dp, s0, max(d/max(rate, min_width*norm2(f%z1)), min_width), &
           on, .false., norm2(f%z1), nb, brk, so, wo, no, te, he, hb)
    case (3)
      call closest_sweep(f%z0, f%z1, f%z3, f%z3 + f%z4, s0, d)
      call face_rule(c, 1.0_dp, s0, max(d/norm2(f%z1), min_width), &
           d.lt.near_on*max(norm2(f%z1), norm2(f%z3), norm2(f%z3 + f%z4)), .false., &
           norm2(f%z1), 0, brk, so, wo, no)
    end select

    ! ca1 = 0: alpha-side shapes fixed; va, vc sum all outer nodes.
    fixa = sum(abs(f%ca1)).le.0
    do i = 1, no
      o = so(i)
      if (i.eq.1 .or. .not.fixa) then
        ca = f%ca0 + o*f%ca1
        do q = 1, npt
          bl(:, q) = c%bq(:, q) + c%tp(q)*ca
        end do
        call local_shapes(c%p, m, la, npt, bl, na)
        va(1:m, 1:npt) = 0
        vc(1:m, 1:npt) = 0
      end if
      pz = f%z0 + o*f%z1
      cb0 = f%cb0 + o*f%cb1
      ln = 1 - f%lcol*o
      nm = 1
      sm(1) = 0
      wm(1) = 1
      if (f%kmid.eq.1) then
        call closest_patch(pz, f%z3, f%z3 + f%z4, .true., s0, v0, d, e)
        rate = max(s0 + v0, 1.0e-3_dp)*norm2(f%z4)
        on = d.lt.near_off*max(norm2(f%z3), norm2(f%z3 + f%z4))
        ! Kinks: closest point of inner ray z3 + th z4 leaves v = 0 or v = ln.
        nb = 0
        if (on) then
          call add_breaks(0.0_dp, dot_product(pz, f%z4), dot_product(pz, f%z3), nb, brk)
          call add_breaks(ln*dot_product(f%z4, f%z4), 2*ln*z34 + dot_product(pz, f%z4), &
               ln*z33 + dot_product(pz, f%z3), nb, brk)
        end if
        re = ln*max(norm2(f%z4), min_width*norm2(f%z3))
        te = -dot_product(pz + ln*f%z3, f%z4)/max(ln*dot_product(f%z4, f%z4), &
             tiny(1.0_dp))
        te = min(max(te, 0.0_dp), 1.0_dp)
        he = norm2(pz + ln*(f%z3 + te*f%z4))/re
        do kk = 1, nb
          dz = f%z3 + brk(kk)*f%z4
          hb(kk) = merge(norm2(pz + ln*dz)/re, huge(1.0_dp), &
               -dot_product(pz, dz).gt.0.5_dp*ln*dot_product(dz, dz))
        end do
        call face_rule(c, 1.0_dp, v0/max(s0 + v0, tiny(1.0_dp)), max(d/rate, min_width), &
             on, .true., norm2(f%z4), nb, brk, sm, wm, nm, te, he, hb)
      end if
      do j = 1, nm
        dz = f%z3 + sm(j)*f%z4
        cb3 = f%cb3 + sm(j)*f%cb4
        dzn = norm2(dz)
        vs = -dot_product(pz, dz)/(dzn*dzn)
        d = norm2(pz + vs*dz)
        call face_rule(c, ln, vs, max(d/dzn, min_width), &
             norm2(pz + min(max(vs, 0.0_dp), ln)*dz).lt.near_on*dzn*ln, .false., dzn, &
             0, brk, sv, wv, nk)

        ! mv(e, ml) = sum_v v^e ma(v, ml) over the rule.
        mv(0:c%p, 1:c%nl) = 0
        mcv(0:c%p, 1:c%nl) = 0
        do k0 = 1, nk, strip
          ns = min(strip, nk - k0 + 1)
          vv = 0
          zn = 0
          ww = 0
          do kk = 1, ns
            vv(kk) = sv(k0 + kk - 1)
            zp = pz + vv(kk)*dz
            rz(kk) = sqrt(dot_product(zp, zp))
            zn(kk) = dot_product(zp, c%nrm)
            ww(kk) = wo(i)*wm(j)*wv(k0 + kk - 1)
            if (f%jp.eq.1) ww(kk) = ww(kk)*vv(kk)
          end do
          rz(ns + 1:) = rz(ns)
          call kernel_strip(c, ns, rz, zn, ww, ma, mc)
          ve = 1
          do e = 0, c%p
            do ml = 1, c%nl
              ! vec
              mv(e, ml) = mv(e, ml) + sum(ve*ma(:, ml))
              if (c%wantc) mcv(e, ml) = mcv(e, ml) + sum(ve*mc(:, ml))
            end do
            ve = ve*vv
          end do
        end do

        ! Beta-side shapes at bl = b0 + v b1 as polynomials cf in v, contracted with mv.
        do q = 1, npt
          b0 = c%bq(:, q) + c%tp(q)*cb0
          b1 = c%tp(q)*cb3
          call v_shapes(c%p, m, lb, b0, b1, cf(:, :, q))
          do jj = 1, m
            va(jj, q) = va(jj, q) + sum(cf(0:c%p, jj, q)*mv(0:c%p, c%mp(q)))
            if (c%wantc) vc(jj, q) = vc(jj, q) + sum(cf(0:c%p, jj, q)*mcv(0:c%p, c%mp(q)))
          end do
        end do
      end do
      if (fixa .and. i.lt.no) cycle
      do q = 1, npt
        do jj = 1, m
          if (f%ax) then
            acc(1:m, jj) = acc(1:m, jj) + (c%wq(q)*va(jj, q))*na(1:m, q)
            if (c%wantc) ccc(1:m, jj) = ccc(1:m, jj) + (c%wq(q)*vc(jj, q))*na(1:m, q)
          else
            acc(1:m, jj) = acc(1:m, jj) + (c%wq(q)*na(jj, q))*va(1:m, q)
            if (c%wantc) ccc(1:m, jj) = ccc(1:m, jj) + (c%wq(q)*na(jj, q))*vc(1:m, q)
          end if
        end do
      end do
    end do

! Finished
    return
  end subroutine add_face


!=========================================================================================
! t-moments ma (A), mc (C) of kernels against Lagrange basis at a strip of face points;
! first ns lanes active; rz = |zp|, zn = zp.n', face weights ww (unused lanes: rz of lane
! ns, ww = 0).  Legendre moments l(d) = int_0^1 P_d(2t-1) e^(i kap t) dt, kap = k rz,
! real and imaginary strips.  Real k, kap <= kap_tay (all lanes): Taylor series in i kap,
! compile-time coefficients; even and odd terms in -kap^2 per lane.  Else |kap| < kap_fwd:
! Miller backward recurrence l(d-1) = l(d+1) - (2d+1) (2i/kap) l(d) from degree
! nd + 8 + |kap|/2 (largest such lane), rescaled past 1e100, normalised by l(0) or l(1)
! (Taylor for |kap| < 1/2).
! |kap| >= kap_fwd: forward recurrence from l(0), l(1), stable for d < |kap|/2.

  pure subroutine kernel_strip(c, ns, rz, zn, ww, ma, mc)
    implicit none

! Parameters
    type(pair_tables), intent(in) :: c
    integer, value :: ns
    real(dp), intent(in) :: rz(strip), zn(strip), ww(strip)
    complex(dp), intent(out) :: ma(strip, max_lagrange), mc(strip, max_lagrange)

! Local variables
    real(dp), parameter :: big = 1.0e100_dp
    real(dp), dimension(strip) :: g, ak, kr, ki, er, ei, rr, ri, l0r, l0i, l1r, l1i, gz
    real(dp), dimension(strip) :: far, fai, fbr, fbi, fcr, fci, wr, wi, tr, ti
    real(dp) :: lr(strip, 0:max_legendre), li(strip, 0:max_legendre), akm, kap_fwd
    real(dp), dimension(strip) :: s0r, s0i, s1r, s1i
    real(dp) :: xr, xi
    integer :: ml, d, ds, kk
    logical :: sel(strip), fwd(strip), grd

    g = ww/(pi4*rz)
    if (c%stat) then
      do ml = 1, c%nl
        ma(:, ml) = c%ga(0, ml)*g
        if (c%wantc) mc(:, ml) = c%gc(0, ml)*(g*zn/rz**2)
      end do
      return
    end if
    kr = c%kr*rz
    ki = c%ki*rz
    ak = c%ak*rz
    if (c%ki.le.0.0_dp .and. c%ki.ge.0.0_dp .and. maxval(ak(1:ns)).le.kap_tay) then
      tr = -ak*ak
      do ml = 1, c%nl
        do kk = 1, strip
          xr = tch_ta(tch_ntay, ml, c%t)
          xi = tch_ta(tch_ntay + 1, ml, c%t)
          do d = tch_ntay - 2, 1, -2
            xr = xr*tr(kk) + tch_ta(d, ml, c%t)
            xi = xi*tr(kk) + tch_ta(d + 1, ml, c%t)
          end do
          ma(kk, ml) = cmplx(xr*g(kk), xi*kr(kk)*g(kk), dp)
        end do
      end do
      if (.not.c%wantc) return
      gz = g*zn/rz**2
      do ml = 1, c%nl
        do kk = 1, strip
          xr = tch_tu(tch_ntay, ml, c%t)
          xi = tch_tu(tch_ntay + 1, ml, c%t)
          do d = tch_ntay - 2, 1, -2
            xr = xr*tr(kk) + tch_tu(d, ml, c%t)
            xi = xi*tr(kk) + tch_tu(d + 1, ml, c%t)
          end do
          mc(kk, ml) = cmplx(xr*gz(kk), xi*kr(kk)*gz(kk), dp)
        end do
      end do
      return
    end if
    call pm_eik(c%k, rz, strip, er, ei)
    ! r = 2i q, l0 = -i q (e - 1), l1 = -i q (e + 1 - 2 l0), q = 1/kap; |kap| < 1/2:
    ! Taylor for l0, l1; below 1e-10: r = 0.
    tr = merge(1/max(ak*ak, tiny(1.0_dp)), 0.0_dp, ak.ge.1.0e-10_dp)
    rr = 2*ki*tr
    ri = 2*kr*tr
    l0r = 0.5_dp*(ri*ei - rr*(er - 1))
    l0i = -0.5_dp*(rr*ei + ri*(er - 1))
    wr = er + 1 - 2*l0r
    wi = ei - 2*l0i
    l1r = 0.5_dp*(ri*wi - rr*wr)
    l1i = -0.5_dp*(rr*wi + ri*wr)
    if (any(ak.lt.0.5_dp)) then
      ! Horner over whole strip: 17 terms give tail < 1e-20 for |kap| < 1/2; other lanes
      ! keep closed form.
      associate (y0r => far, y0i => fai, y1r => fbr, y1i => fbi, ymt => fcr)
      y0r = sc0(16)
      y0i = 0
      y1r = sc1(16)
      y1i = 0
      do d = 15, 0, -1
        ymt = sc0(d) - ki*y0r - kr*y0i
        y0i = kr*y0r - ki*y0i
        y0r = ymt
        ymt = sc1(d) - ki*y1r - kr*y1i
        y1i = kr*y1r - ki*y1i
        y1r = ymt
      end do
      sel = ak.lt.0.5_dp
      l0r = merge(y0r, l0r, sel)
      l0i = merge(y0i, l0i, sel)
      l1r = merge(y1r, l1r, sel)
      l1i = merge(y1i, l1i, sel)
      end associate
    end if
    ! Start degree from active lanes below kap_fwd; padding lanes repeat lane ns.
    kap_fwd = 2*c%nd + 40
    fwd = .false.
    fwd(1:ns) = ak(1:ns).ge.kap_fwd
    akm = 0
    do kk = 1, ns
      if (.not.fwd(kk)) akm = max(akm, ak(kk))
    end do
    ds = c%nd + 8 + ceiling(0.5_dp*akm)
    ! f(d-1) = f(d+1) - (2d+1) r f(d) from f(ds+1) = 0, f(ds) = 1; three steps per turn,
    ! rotating fa, fb, fc.  Lane past big scaled down with its stored values (only
    ! |kap| < 0.02 can get there).
    grd = any(ak(1:ns).ge.1.0e-10_dp .and. ak(1:ns).lt.0.02_dp)
    far = 0
    fai = 0
    fbr = 1
    fbi = 0
    d = ds
    do while (d.ge.3)
      call miller(d, c%nd, rr, ri, far, fai, fbr, fbi, fcr, fci, lr, li)
      call miller(d - 1, c%nd, rr, ri, fbr, fbi, fcr, fci, far, fai, lr, li)
      call miller(d - 2, c%nd, rr, ri, fcr, fci, far, fai, fbr, fbi, lr, li)
      d = d - 3
      if (.not.grd) cycle
      sel = abs(far).gt.big .or. abs(fai).gt.big
      if (any(sel)) then
        tr = merge(1/big, 1.0_dp, sel)
        far = far*tr
        fai = fai*tr
        fbr = fbr*tr
        fbi = fbi*tr
        do kk = max(d, 0), c%nd
          lr(:, kk) = lr(:, kk)*tr
          li(:, kk) = li(:, kk)*tr
        end do
      end if
    end do
    if (d.eq.2) then
      call miller(2, c%nd, rr, ri, far, fai, fbr, fbi, fcr, fci, lr, li)
      call miller(1, c%nd, rr, ri, fbr, fbi, fcr, fci, far, fai, lr, li)
    else if (d.eq.1) then
      call miller(1, c%nd, rr, ri, far, fai, fbr, fbi, fcr, fci, lr, li)
    end if
    ! Scale each lane by w/l(d), d = 0 or 1 (larger |l|); er, ei spent.
    associate (qr => er, qi => ei)
    sel = l0r**2 + l0i**2.ge.l1r**2 + l1i**2
    wr = merge(l0r, l1r, sel)
    wi = merge(l0i, l1i, sel)
    tr = merge(lr(:, 0), lr(:, 1), sel)
    ti = merge(li(:, 0), li(:, 1), sel)
    qr = 1/max(tr*tr + ti*ti, tiny(1.0_dp))
    qi = (wi*tr - wr*ti)*qr
    qr = (wr*tr + wi*ti)*qr
    do d = 0, c%nd
      tr = lr(:, d)
      lr(:, d) = qr*tr - qi*li(:, d)
      li(:, d) = qr*li(:, d) + qi*tr
    end do
    end associate
    if (any(fwd)) then
      ! l(d+1) = l(d-1) + (2d+1) r l(d) from l(0), l(1); lanes >= kap_fwd.
      far = l0r
      fai = l0i
      fbr = l1r
      fbi = l1i
      lr(:, 0) = merge(far, lr(:, 0), fwd)
      li(:, 0) = merge(fai, li(:, 0), fwd)
      lr(:, 1) = merge(fbr, lr(:, 1), fwd)
      li(:, 1) = merge(fbi, li(:, 1), fwd)
      do d = 1, c%nd - 1
        fcr = far + (2*d + 1)*(rr*fbr - ri*fbi)
        fci = fai + (2*d + 1)*(rr*fbi + ri*fbr)
        lr(:, d + 1) = merge(fcr, lr(:, d + 1), fwd)
        li(:, d + 1) = merge(fci, li(:, d + 1), fwd)
        far = fbr
        fai = fbi
        fbr = fcr
        fbi = fci
      end do
    end if
    if (any(ak.lt.1.0e-10_dp)) then
      do kk = 1, strip
        if (ak(kk).ge.1.0e-10_dp) cycle
        lr(kk, 0:c%nd) = 0
        li(kk, 0:c%nd) = 0
        lr(kk, 0) = 1 - 0.5_dp*ki(kk)
        li(kk, 0) = 0.5_dp*kr(kk)
        lr(kk, 1) = -ki(kk)/6
        li(kk, 1) = kr(kk)/6
      end do
    end if
    ! ma = s0 g; if wanted mc = (s1 - i kap s0) g zn/rz^2; per Lagrange node.
    if (c%wantc) gz = g*zn/rz**2
    do ml = 1, c%nl
      s0r = 0
      s0i = 0
      do d = 0, c%nd
        ! vec
        s0r = s0r + lr(:, d)*c%ga(d, ml)
        s0i = s0i + li(:, d)*c%ga(d, ml)
      end do
      ma(:, ml) = cmplx(s0r*g, s0i*g, dp)
      if (.not.c%wantc) cycle
      s1r = 0
      s1i = 0
      do d = 0, c%nd
        ! vec
        s1r = s1r + lr(:, d)*c%gc(d, ml)
        s1i = s1i + li(:, d)*c%gc(d, ml)
      end do
      mc(:, ml) = cmplx((s1r + kr*s0i + ki*s0r)*gz, (s1i - kr*s0r + ki*s0i)*gz, dp)
    end do

! Finished
    return
  end subroutine kernel_strip


!=========================================================================================
! One Miller step over lanes, fc = fa - (2d+1) r fb (r = rr + i ri); stored as degree
! d - 1 moment if <= nd.

  pure subroutine miller(d, nd, rr, ri, far, fai, fbr, fbi, fcr, fci, lr, li)
    implicit none

! Parameters
    integer, value :: d, nd
    real(dp), intent(in), dimension(strip) :: rr, ri, far, fai, fbr, fbi
    real(dp), intent(out), dimension(strip) :: fcr, fci
    real(dp), intent(inout) :: lr(strip, 0:max_legendre), li(strip, 0:max_legendre)

    ! vec
    fcr = far - (2*d + 1)*(rr*fbr - ri*fbi)
    fci = fai - (2*d + 1)*(rr*fbi + ri*fbr)
    if (d - 1.le.nd) then
      lr(:, d - 1) = fcr
      li(:, d - 1) = fci
    end if

! Finished
    return
  end subroutine miller


!=========================================================================================
! Appends roots of a x^2 + b x + cc (a = 0: linear) in (brk_eps, 1 - brk_eps) to nb
! breakpoints brk.

  pure subroutine add_breaks(a, b, cc, nb, brk)
    implicit none

! Parameters
    real(dp), value :: a, b, cc
    integer, intent(inout) :: nb
    real(dp), intent(inout) :: brk(4)

! Local variables
    real(dp) :: r(2), disc
    integer :: i, nr

    nr = 0
    if (a.le.0.0_dp) then
      if (abs(b).gt.0.0_dp) then
        nr = 1
        r(1) = -cc/b
      end if
    else
      disc = b*b - 4*a*cc
      if (disc.ge.0.0_dp) then
        nr = 2
        r(1) = (-b - sign(sqrt(disc), b))/(2*a)
        r(2) = r(1)
        if (abs(r(1)).gt.0.0_dp) r(2) = cc/(a*r(1))
      end if
    end if
    do i = 1, nr
      if (r(i).gt.brk_eps .and. r(i).lt.1 - brk_eps .and. nb.lt.4) then
        nb = nb + 1
        brk(nb) = r(i)
      end if
    end do

! Finished
    return
  end subroutine add_breaks


!=========================================================================================
! Rule s, ws on [0, ln], base order n (nmid on middle level), oscillation points for
! phase |k| dzn per unit v.  If on: sinh-mapped per piece between nb breakpoints brk
! (fractions of ln) about nearest feature: cen (width h), cen2 (h2), breakpoints (hb);
! reach = width + distance to piece; later candidates win ties.  Piece with nearest
! feature at one end and another reaching from the other end: halved, each half about
! its own end (near ridge entering and leaving).

  pure subroutine face_rule(c, ln, cen, h, on, mid, dzn, nb, brk, s, ws, nk, cen2, h2, hb)
    implicit none

! Parameters
    type(pair_tables), intent(in) :: c
    real(dp), value :: ln, cen, h
    logical, value :: on, mid
    real(dp), value :: dzn
    integer, value :: nb
    real(dp), intent(in) :: brk(4)
    real(dp), intent(out) :: s(max_gauss), ws(max_gauss)
    integer, intent(out) :: nk
    real(dp), value, optional :: cen2, h2
    real(dp), intent(in), optional :: hb(4)

! Local variables
    real(dp) :: b(5), cc(6), hc(6), lo, hi, t, u, reach(6), rb, ro
    integer :: i, j, k, np, nc, ib, io

    if (.not.on .or. (nb.eq.0 .and. .not.present(cen2))) then
      call pm_sinh_rule(merge(c%nmid, c%n, mid), c%nj, c%ak*dzn, 0.0_dp, ln, cen, h, on, &
           s, ws, nk)
      return
    end if
    b(1:nb) = brk(1:nb)*ln
    hc(1:nb) = huge(1.0_dp)
    if (present(hb)) hc(1:nb) = hb(1:nb)
    b(nb + 1) = ln
    do i = 2, nb
      t = b(i)
      u = hc(i)
      do j = i - 1, 1, -1
        if (b(j).le.t) exit
        b(j + 1) = b(j)
        hc(j + 1) = hc(j)
      end do
      b(j + 1) = t
      hc(j + 1) = u
    end do
    ! Candidates, breakpoints first so they win ties.
    cc(1:nb) = b(1:nb)
    nc = nb + 1
    cc(nc) = cen
    hc(nc) = h
    if (present(cen2)) then
      nc = nc + 1
      cc(nc) = cen2
      hc(nc) = h2
    end if
    nk = 0
    lo = 0
    do i = 1, nb + 1
      hi = b(i)
      ib = 1
      do k = 1, nc
        reach(k) = hc(k) + max(lo - cc(k), cc(k) - hi, 0.0_dp)
        if (reach(k).lt.reach(ib)) ib = k
      end do
      ! Best feature at an end (within its width): best at other end takes other half if
      ! it reaches the piece within a tenth of its length.
      io = 0
      if (cc(ib).le.lo + hc(ib) .or. cc(ib).ge.hi - hc(ib)) then
        ro = 0.1_dp*(hi - lo)
        do k = 1, nc
          if (merge(cc(k).ge.hi - hc(k), cc(k).le.lo + hc(k), cc(ib).le.lo + hc(ib)) &
               .and. reach(k).lt.ro) then
            ro = reach(k)
            io = k
          end if
        end do
      end if
      j = merge(c%nmid, c%n, mid)
      if (io.eq.0) then
        call pm_sinh_rule(j, c%nj, c%ak*dzn, lo, hi, cc(ib), hc(ib), on, s(nk + 1:), &
             ws(nk + 1:), np)
        nk = nk + np
      else
        rb = 0.5_dp*(lo + hi)
        if (cc(ib).gt.cc(io)) then
          k = ib
          ib = io
          io = k
        end if
        call pm_sinh_rule(j, c%nj, c%ak*dzn, lo, rb, cc(ib), hc(ib), on, s(nk + 1:), &
             ws(nk + 1:), np)
        nk = nk + np
        call pm_sinh_rule(j, c%nj, c%ak*dzn, rb, hi, cc(io), hc(io), on, s(nk + 1:), &
             ws(nk + 1:), np)
        nk = nk + np
      end if
      lo = hi
    end do

! Finished
    return
  end subroutine face_rule


!=========================================================================================
! Order-p shapes v(j, q) at local barycentric points bl(:, q); lab(:, j) = node j
! exponents at local vertices.

  pure subroutine local_shapes(p, m, lab, npt, bl, v)
    implicit none

! Parameters
    integer, value :: p, m
    integer, intent(in) :: lab(3, pm_max_shapes)
    integer, value :: npt
    real(dp), intent(in) :: bl(3, max_points)
    real(dp), intent(out) :: v(pm_max_shapes, max_points)

! Local variables
    real(dp) :: r(0:3, 3)
    integer :: i, j, q

    r(0, :) = 1
    do q = 1, npt
      do i = 1, p
        r(i, :) = r(i - 1, :)*(p*bl(:, q) - (i - 1))*one_over(i)
      end do
      do j = 1, m
        v(j, q) = r(lab(1, j), 1)*r(lab(2, j), 2)*r(lab(3, j), 3)
      end do
    end do

! Finished
    return
  end subroutine local_shapes


!=========================================================================================
! cf(e, j) = coefficient of v^e in order-p N_j at local barycentrics b0 + v b1;
! lab(:, j) = node j exponents at local vertices.

  pure subroutine v_shapes(p, m, lab, b0, b1, cf)
    implicit none

! Parameters
    integer, value :: p, m
    integer, intent(in) :: lab(3, pm_max_shapes)
    real(dp), intent(in) :: b0(3), b1(3)
    real(dp), intent(out) :: cf(0:3, pm_max_shapes)

! Local variables
    real(dp) :: pc(0:3, 0:3, 3), t(0:3), a0, a1
    integer :: c, i, e, j, e1, e2

    ! pc(e, i, c) = coefficient of v^e in R_i(b0(c) + v b1(c)).
    pc = 0
    do c = 1, 3
      pc(0, 0, c) = 1
      do i = 1, p
        a0 = (p*b0(c) - (i - 1))*one_over(i)
        a1 = p*b1(c)*one_over(i)
        pc(0, i, c) = a0*pc(0, i - 1, c)
        do e = 1, i
          pc(e, i, c) = a0*pc(e, i - 1, c) + a1*pc(e - 1, i - 1, c)
        end do
      end do
    end do
    do j = 1, m
      t = 0
      do e1 = 0, lab(1, j)
        do e2 = 0, lab(2, j)
          t(e1 + e2) = t(e1 + e2) + pc(e1, lab(1, j), 1)*pc(e2, lab(2, j), 2)
        end do
      end do
      cf(:, j) = 0
      do e1 = 0, lab(1, j) + lab(2, j)
        do e2 = 0, lab(3, j)
          cf(e1 + e2, j) = cf(e1 + e2, j) + t(e1)*pc(e2, lab(3, j), 3)
        end do
      end do
    end do

! Finished
    return
  end subroutine v_shapes


!=========================================================================================
! Closest point to 0 of p0 + s a + v b on unit square (tri false) or triangle s, v >= 0,
! s + v <= 1; distance d; e = 0 interior, else active edge (1: s = 0, 2: v = 0,
! 3: s = 1 or s + v = 1, 4: v = 1).

  pure subroutine closest_patch(p0, a, b, tri, s, v, d, e)
    implicit none

! Parameters
    real(dp), intent(in) :: p0(3), a(3), b(3)
    logical, value :: tri
    real(dp), intent(out) :: s, v, d
    integer, intent(out) :: e

! Local variables
    real(dp) :: aa, ab, bb, det, s1, v1, u, du, q(3), g(3)
    integer :: ie, je
    integer, parameter :: order(4) = [1, 3, 2, 4]

    aa = dot_product(a, a)
    ab = dot_product(a, b)
    bb = dot_product(b, b)
    det = aa*bb - ab*ab
    s = 0
    v = 0
    e = 1
    d = huge(1.0_dp)
    ! Interior only if directions clear of parallel (else noise; minimum on an edge).
    if (det.gt.par_eps*aa*bb) then
      s1 = (ab*dot_product(p0, b) - bb*dot_product(p0, a))/det
      v1 = (ab*dot_product(p0, a) - aa*dot_product(p0, b))/det
      if (min(s1, v1).ge.0 .and. merge(s1 + v1, max(s1, v1), tri).le.1) then
        s = s1
        v = v1
        d = norm2(p0 + s*a + v*b)
        e = 0
        return
      end if
    end if
    ! Edges along b (s = 0, 1) first so edges along a win ties: a ridge along s has its
    ! feature where it crosses an edge along a.
    do je = 1, merge(3, 4, tri)
      ie = order(je)
      select case (ie)
      case (1)
        q = p0
        g = b
      case (2)
        q = p0
        g = a
      case (3)
        q = p0 + a
        g = merge(b - a, b, tri)
      case default
        q = p0 + b
        g = a
      end select
      u = min(max(-dot_product(q, g)/dot_product(g, g), 0.0_dp), 1.0_dp)
      du = norm2(q + u*g)
      if (du.le.d) then
        d = du
        e = ie
        select case (ie)
        case (1)
          s = 0
          v = u
        case (2)
          s = u
          v = 0
        case (3)
          s = merge(1 - u, 1.0_dp, tri)
          v = u
        case default
          s = u
          v = 1
        end select
      end if
    end do

! Finished
    return
  end subroutine closest_patch


!=========================================================================================
! Distance d from 0 to prism z0 + s z1 + a u + b w (s in [0, 1], a, b >= 0, a + b <= 1),
! parameter s of closest point: min over five faces; sides win ties with ends.

  pure subroutine closest_sweep(z0, z1, u, w, s, d)
    implicit none

! Parameters
    real(dp), intent(in) :: z0(3), z1(3), u(3), w(3)
    real(dp), intent(out) :: s, d

! Local variables
    real(dp) :: r1, r2, dj
    integer :: e

    call closest_patch(z0, u, w, .true., r1, r2, d, e)
    s = 0
    call closest_patch(z0 + z1, u, w, .true., r1, r2, dj, e)
    if (dj.le.d) then
      d = dj
      s = 1
    end if
    call closest_patch(z0, z1, u, .false., r1, r2, dj, e)
    if (dj.le.d) then
      d = dj
      s = r1
    end if
    call closest_patch(z0, z1, w, .false., r1, r2, dj, e)
    if (dj.le.d) then
      d = dj
      s = r1
    end if
    call closest_patch(z0 + u, z1, w - u, .false., r1, r2, dj, e)
    if (dj.le.d) then
      d = dj
      s = r1
    end if

! Finished
    return
  end subroutine closest_sweep

end module pm_touch
