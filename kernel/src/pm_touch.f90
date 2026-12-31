! Galerkin moments of touching pairs (self, common edge, common vertex), kernel
! g = e^(ikR)/(4 pi R) (handbook sec:touch).
!   Pyramid maps x - y = t zp, zp on a face of the pair: the Jacobian cancels 1/R and
!     (x - y).n'/R^3; radial t integrals exact via Legendre moments of e^(i kap t).
!   Face levels: panelled Gauss-Legendre; one sinh map for each near branch point of the
!     integrand (add_point, add_line, add_turn), cut midway between them (level_rule).
!   Shapes exact: moments of the kernel per face, on a lattice of shape values.

module pm_touch
! Constants
  use pm_kinds, only: dp, pi4
! Interfaces
  use pm_quadrature, only: pm_sinh_rule, pm_sinh_interval, pm_max_extra
  use pm_tables, only: tch_nl, tch_nd, tch_ga, tch_gc, tch_start, tch_bq, tch_tp, &
       tch_wq, tch_mp, tch_ntay, tch_ta, tch_tu, tch_lag
  use pm_shapes, only: pm_shape_nodes, pm_max_shapes
  use pm_geom, only: cross3
  use pm_fmath, only: pm_eik

  implicit none

! Private by default.
  private

! Public entities.
  public :: pm_touch_tri
  public :: pm_touch_edge

! Constant definitions
! Max base order, level points (at most 8 pieces), inner strip points.
  integer, parameter :: max_order = 32
  integer, parameter :: max_gauss = 8*pm_sinh_interval
  integer, parameter :: strip = 8
  integer, parameter :: max_lagrange = 7
  integer, parameter :: max_simplex = 12
  integer, parameter :: max_points = max_lagrange*max_simplex
  integer, parameter :: max_legendre = 8
  ! Tensor points at all lattice nodes of a face: 4 x 84 (self), 10 x 28 (edge), p = 3.
  integer, parameter :: max_eval = 4*max_points
  ! Regimes of kernel_strip in |kap|.  Real k up to kap_tay: Taylor t-moments, tch_ntay +
  ! 1 terms, four fewer up to each kap_n (tail < 1e-12).  Any k from kap_tay: forward
  ! recurrence (error < 1e-11).  Below kap_series: l0, l1 by series; below kap_guard:
  ! Miller values can overflow; below kap_zero: limit of kap = 0.
  real(dp), parameter :: kap_tay = 4.0_dp
  real(dp), parameter :: kap_n(4) = [0.5_dp, 1.1_dp, 2.0_dp, 3.0_dp]
  real(dp), parameter :: kap_series = 0.5_dp
  real(dp), parameter :: kap_guard = 0.02_dp
  real(dp), parameter :: kap_zero = 1.0e-10_dp
  ! Inner level: sinh map if d < size/2, ties too; foot of 0 at most foot_tol off a ray.
  real(dp), parameter :: near_on = 0.5_dp + 1.0e-12_dp
  real(dp), parameter :: min_width = 1.0e-15_dp
  real(dp), parameter :: foot_tol = 0.05_dp
  real(dp), parameter :: par_eps = 1.0e-8_dp
  real(dp), parameter :: bary1(3) = [1.0_dp, 0.0_dp, 0.0_dp]
  real(dp), parameter :: bary2(3) = [0.0_dp, 1.0_dp, 0.0_dp]
  real(dp), parameter :: bary3(3) = [0.0_dp, 0.0_dp, 1.0_dp]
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

  ! Features farther than near_f are smooth; a map covers a feature farther from [0, 1]
  ! than cover x its separation.
  real(dp), parameter :: near_f = 0.5_dp, cover = 1.0_dp

! Type definitions
  type pair_tables
    ! Order p, m shapes, nl Lagrange nodes in t, np tensor points, Legendre degree nd,
    ! base orders n, nmid (middle levels), max nj extra oscillation points; table t;
    ! nc parts: 1, 2 real and imaginary A; 3, 4 C (if wanted).
    integer :: p, m, nl, np, nd, n, nmid, nj, t, nc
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
    ! Points x - y = t zp of one part of the pair boundary (fig:touch, tab:touch).
    ! Face point zp = z0 + o z1 + v (z3 + th z4): levels outer o, middle th, inner v in
    ! [0, 1 - cut o].  Local barycentrics of x and y: (1 - t) mu + t c, mu on the shared
    ! simplex; c = ca0 + o ca1 on the alpha side (x if alpha_x, else y),
    ! c = cb0 + o cb1 + v (cb3 + th cb4) on the beta side.
    logical :: alpha_x
    ! Levels of this face; without outer o = 0, without middle th = 0.
    logical :: outer = .false., middle = .false.
    integer :: cut = 0
    real(dp), dimension(3) :: ca0, ca1 = 0, cb0, cb1 = 0, cb3, cb4 = 0
    real(dp), dimension(3) :: z0, z1 = 0, z3, z4 = 0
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
    real(dp) :: acc(pm_max_shapes, pm_max_shapes, 4)
    real(dp) :: e(3, 4), nv(3), a2t, a2s, dmax
    integer :: it(3), js(3), ix(3), iy(3), abc(3, pm_max_shapes), bet(3)
    integer :: nsh, m, i, j, jj, st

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
    nv = nv/a2s
    acc = 0
    select case (nsh)
    case (3)
      ! Self (level v): e1, e2 from vertex 1, pt vertex order both sides.
      ix = [1, 2, 3]
      e(:, 1) = pt(:, 2) - pt(:, 1)
      e(:, 2) = pt(:, 3) - pt(:, 1)
      call setup(p, k, n, 0, 2, dmax, ix, ix, .false., nv, cx)
      call add_face(cx, face(alpha_x=.true., ca0=bary1, &
           cb0=bary2, cb3=bary3 - bary2, &
           z0=e(:, 1), z3=e(:, 2) - e(:, 1)), acc)
      call add_face(cx, face(alpha_x=.false., ca0=bary3, &
           cb0=bary1, cb3=bary2 - bary1, &
           z0=e(:, 2), z3=-e(:, 1)), acc)
      call add_face(cx, face(alpha_x=.true., ca0=bary2, &
           cb0=bary3, cb3=bary1 - bary3, &
           z0=e(:, 2) - e(:, 1), z3=-e(:, 2)), acc)
    case (2)
      ! Common edge (levels o, v): local vertices 1, 2 shared; from vertex 1, e1 along
      ! edge, e2, e3 to opposite vertices of pt, ps.
      ix = [it(1), it(2), 6 - it(1) - it(2)]
      iy = [js(1), js(2), 6 - js(1) - js(2)]
      e(:, 1) = pt(:, ix(2)) - pt(:, ix(1))
      e(:, 2) = pt(:, ix(3)) - pt(:, ix(1))
      e(:, 3) = ps(:, iy(3)) - pt(:, ix(1))
      call setup(p, k, n, 1, 1, dmax, ix, iy, want_c, nv, cx)
      call add_face(cx, face(alpha_x=.true., outer=.true., &
           ca0=bary3, ca1=bary2 - bary3, &
           cb0=bary1, cb3=bary3 - bary1, &
           z0=e(:, 2), z1=e(:, 1) - e(:, 2), z3=-e(:, 3)), acc)
      call add_face(cx, face(alpha_x=.false., outer=.true., cut=1, ca0=bary3, &
           cb0=bary1, cb1=bary2 - bary1, cb3=bary3 - bary1, &
           z0=-e(:, 3), z1=e(:, 1), z3=e(:, 2)), acc)
      call add_face(cx, face(alpha_x=.true., outer=.true., cut=1, ca0=bary3, &
           cb0=bary1, cb1=bary2 - bary1, cb3=bary3 - bary1, &
           z0=e(:, 2), z1=-e(:, 1), z3=-e(:, 3)), acc)
      call add_face(cx, face(alpha_x=.false., outer=.true., &
           ca0=bary3, ca1=bary2 - bary3, &
           cb0=bary1, cb3=bary3 - bary1, &
           z0=-e(:, 3), z1=e(:, 3) - e(:, 1), z3=e(:, 2)), acc)
    case default
      ! Common vertex (levels o, theta, v): local vertex 1 shared; edges e1, e2 of pt, e3,
      ! e4 of ps.
      ix = [it(1), mod(it(1), 3) + 1, mod(it(1) + 1, 3) + 1]
      iy = [js(1), mod(js(1), 3) + 1, mod(js(1) + 1, 3) + 1]
      e(:, 1) = pt(:, ix(2)) - pt(:, ix(1))
      e(:, 2) = pt(:, ix(3)) - pt(:, ix(1))
      e(:, 3) = ps(:, iy(2)) - pt(:, ix(1))
      e(:, 4) = ps(:, iy(3)) - pt(:, ix(1))
      call setup(p, k, n, 2, 0, dmax, ix, iy, want_c, nv, cx)
      call add_face(cx, face(alpha_x=.true., outer=.true., middle=.true., &
           ca0=bary3, ca1=bary2 - bary3, &
           cb0=bary1, cb3=bary2 - bary1, cb4=bary3 - bary2, &
           z0=e(:, 2), z1=e(:, 1) - e(:, 2), z3=-e(:, 3), z4=e(:, 3) - e(:, 4)), acc)
      call add_face(cx, face(alpha_x=.false., outer=.true., middle=.true., &
           ca0=bary3, ca1=bary2 - bary3, &
           cb0=bary1, cb3=bary2 - bary1, cb4=bary3 - bary2, &
           z0=-e(:, 4), z1=e(:, 4) - e(:, 3), z3=e(:, 1), z4=e(:, 2) - e(:, 1)), acc)
    end select
    if (nsh.eq.3) then
      ! Shape j of ps = shape jj of pt; faces cover half of T x T, A = acc + acc^T.
      call pm_shape_nodes(p, abc, st)
      do j = 1, m
        bet(it) = abc(js, j)
        do jj = 1, m
          if (any(abc(:, jj).ne.bet)) cycle
          a(1:m, j) = cmplx(acc(1:m, jj, 1) + acc(jj, 1:m, 1), &
               acc(1:m, jj, 2) + acc(jj, 1:m, 2), dp)*(a2t*a2t)
        end do
      end do
    else
      a(1:m, 1:m) = cmplx(acc(1:m, 1:m, 1), acc(1:m, 1:m, 2), dp)*(a2t*a2s)
      c(1:m, 1:m) = cmplx(acc(1:m, 1:m, 3), acc(1:m, 1:m, 4), dp)*(a2t*a2s)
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
    real(dp) :: acc(pm_max_shapes, pm_max_shapes, 4)
    real(dp) :: e(3, 4), nv(3), dmax
    integer :: ia, ib, ja, jb, i0, i1, j0, ix(3), iy(3), m, j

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
    nv = 0
    acc = 0
    if (ja.gt.0 .and. jb.gt.0) then
      ! Both ends shared (level v): from first, e1 along edge, e3 to third vertex of ps.
      ix = [ia, ib, l]
      iy = [ja, jb, 6 - ja - jb]
      e(:, 1) = pt(:, ib) - pt(:, ia)
      e(:, 3) = ps(:, iy(3)) - pt(:, ia)
      call setup(p, k, n, 0, 1, dmax, ix, iy, .false., nv, cx)
      call add_face(cx, face(alpha_x=.true., ca0=bary2, &
           cb0=bary1, cb3=bary3 - bary1, &
           z0=e(:, 1), z3=-e(:, 3)), acc)
      call add_face(cx, face(alpha_x=.false., ca0=bary3, &
           cb0=bary1, cb3=bary2 - bary1, &
           z0=-e(:, 3), z3=e(:, 1)), acc)
      call add_face(cx, face(alpha_x=.true., ca0=bary1, &
           cb0=bary3, cb3=bary2 - bary3, &
           z0=-e(:, 3), z3=e(:, 3) - e(:, 1)), acc)
    else
      ! One end shared (levels theta, v and o, v): e1 edge from it; e3, e4 edges of ps
      ! from it.
      i0 = merge(ia, ib, ja.gt.0)
      i1 = merge(ib, ia, ja.gt.0)
      j0 = max(ja, jb)
      ix = [i0, i1, l]
      iy = [j0, mod(j0, 3) + 1, mod(j0 + 1, 3) + 1]
      e(:, 1) = pt(:, i1) - pt(:, i0)
      e(:, 3) = ps(:, iy(2)) - pt(:, i0)
      e(:, 4) = ps(:, iy(3)) - pt(:, i0)
      call setup(p, k, n, 1, 0, dmax, ix, iy, .false., nv, cx)
      call add_face(cx, face(alpha_x=.true., middle=.true., ca0=bary2, &
           cb0=bary1, cb3=bary2 - bary1, cb4=bary3 - bary2, &
           z0=e(:, 1), z3=-e(:, 3), z4=e(:, 3) - e(:, 4)), acc)
      call add_face(cx, face(alpha_x=.false., outer=.true., &
           ca0=bary2, ca1=bary3 - bary2, &
           cb0=bary1, cb3=bary2 - bary1, &
           z0=-e(:, 3), z1=e(:, 3) - e(:, 4), z3=e(:, 1)), acc)
    end if
    b(1:m, 1:m) = cmplx(acc(1:m, 1:m, 1), acc(1:m, 1:m, 2), dp)*(norm2(e(:, 1)) &
         *norm2(cross3(ps(:, 2) - ps(:, 1), ps(:, 3) - ps(:, 1))))

! Finished
    return
  end subroutine pm_touch_edge


!=========================================================================================
! Pair tables: orders (base n, middle nmid, max nj oscillation points for diameter dmax),
! shape exponents at local vertices ix, iy; from pm_tables: Lagrange nodes in t, Legendre
! coefficients of t^ka (1-t)^kb L_m(t) (C kernel t^(ka-1); k = 0: p+2 Gauss nodes,
! weights), tensor points on the shared simplex of dimension kb.

  pure subroutine setup(p, k, n, ka, kb, dmax, ix, iy, wantc, nrm, cx)
    implicit none

! Parameters
    integer, value :: p
    complex(dp), value :: k
    integer, value :: n, ka, kb
    real(dp), value :: dmax
    integer, intent(in) :: ix(3), iy(3)
    logical, value :: wantc
    real(dp), intent(in) :: nrm(3)
    type(pair_tables), intent(out) :: cx

! Local variables
    integer :: abc(3, pm_max_shapes), st, j, t, i0

    cx%p = p
    cx%m = (p + 1)*(p + 2)/2
    cx%n = min(max(n, 1), max_order)
    cx%k = k
    cx%kr = real(k, dp)
    cx%ki = aimag(k)
    cx%ak = abs(k)
    cx%stat = cx%ak.le.0.0_dp
    cx%wantc = wantc
    cx%nrm = nrm
    cx%nc = merge(4, 2, wantc)
    call pm_shape_nodes(p, abc, st)
    do j = 1, cx%m
      cx%lx(:, j) = abc(ix, j)
      cx%ly(:, j) = abc(iy, j)
    end do
    ! Middle levels: 2 points less, but order 8 needs all.
    cx%nmid = merge(cx%n, max(2, cx%n - 2), cx%n.eq.8)
    cx%nj = min(pm_max_extra, ceiling(0.5_dp*cx%ak*dmax))
    ! Table t: case (ka, kb) (pm_tables order), order p, k = 0.
    t = 3*(2 - ka - kb) + kb + 1 + 5*(p - 1) + merge(15, 0, cx%stat)
    cx%t = t
    cx%nl = tch_nl(t)
    cx%nd = tch_nd(t)
    cx%ga = tch_ga(:, :, t)
    cx%gc = tch_gc(:, :, t)
    i0 = tch_start(t) - 1
    cx%np = tch_start(t + 1) - tch_start(t)
    cx%bq(:, 1:cx%np) = tch_bq(:, i0 + 1:i0 + cx%np)
    cx%tp(1:cx%np) = tch_tp(i0 + 1:i0 + cx%np)
    cx%wq(1:cx%np) = tch_wq(i0 + 1:i0 + cx%np)
    cx%mp(1:cx%np) = tch_mp(i0 + 1:i0 + cx%np)

! Finished
    return
  end subroutine setup


!=========================================================================================
! Adds face f to acc.  o, th rules: level_rule about the branch points of the levels
! below: ends of the inner rays, and their lines where the foot of 0 is on the ray.
! The levels add up moments of the kernel; shapes enter once per face (add_shapes).

  pure subroutine add_face(cx, f, acc)
    implicit none

! Parameters
    type(pair_tables), intent(in) :: cx
    type(face), intent(in) :: f
    real(dp), intent(inout) :: acc(pm_max_shapes, pm_max_shapes, 4)

! Local variables
    real(dp) :: so(max_gauss), wo(max_gauss), sm(max_gauss), wm(max_gauss)
    real(dp) :: sv(max_gauss), wv(max_gauss)
    real(dp) :: mo(0:3, max_lagrange, 4, 0:3, 0:3), mi(0:3, max_lagrange, 4, 0:3)
    real(dp) :: mv(0:3, max_lagrange, 4), ms(strip, max_lagrange, 4), vp(0:3, strip)
    real(dp), dimension(strip) :: vv, ww, zx, zy, zz, rz, zn
    real(dp) :: pz(3), dz(3), fc(8), fh(8), ar(0:3), pw, o, d, ln, vs, dzn
    integer :: i, j, k0, kk, b, e, ic, ml, ns, no, nm, nk, nf, nl, pa, px, pt, po

    nl = cx%nl
    ! Degrees: alpha side in o; beta side in x = v th (middle) or x = o; moments in th, o.
    pa = merge(cx%p, 0, any(abs(f%ca1).gt.0))
    px = merge(cx%p, 0, any(abs(f%cb1).gt.0) .or. any(abs(f%cb4).gt.0))
    pt = merge(px, 0, f%middle)
    po = merge(pa, max(pa, px), f%middle)

    ! Outer rule; sinh width = closest distance over its growth rate in o.
    no = 1
    so(1) = 0
    wo(1) = 1
    nf = 0
    if (f%outer .and. .not.f%middle) then
      ! Ends v = 0, v = 1 - cut o of the inner ray; its line if the foot is on it.
      call add_point(f%z0, f%z1, nf, fc, fh)
      call add_point(f%z0 + f%z3, f%z1 - f%cut*f%z3, nf, fc, fh)
      call add_line(f%z0, f%z1, f%z3, 1.0_dp, real(f%cut, dp), nf, fc, fh)
      call level_rule(cx, cx%n, norm2(f%z1), nf, fc, fh, so, wo, no)
    else if (f%outer) then
      call add_line(f%z0, f%z1, f%z3, 1.0_dp, 0.0_dp, nf, fc, fh)
      call add_line(f%z0, f%z1, f%z3 + f%z4, 1.0_dp, 0.0_dp, nf, fc, fh)
      call add_line(f%z0 + f%z3, f%z1, f%z4, 1.0_dp, 0.0_dp, nf, fc, fh)
      call add_point(f%z0, f%z1, nf, fc, fh)
      call add_point(f%z0 + f%z3, f%z1, nf, fc, fh)
      call add_point(f%z0 + f%z3 + f%z4, f%z1, nf, fc, fh)
      call level_rule(cx, cx%n, norm2(f%z1), nf, fc, fh, so, wo, no)
    end if

    mo(:, 1:nl, 1:cx%nc, 0:pt, 0:po) = 0
    do i = 1, no
      o = so(i)
      pz = f%z0 + o*f%z1
      ln = 1 - f%cut*o
      nm = 1
      sm(1) = 0
      wm(1) = 1
      if (f%middle) then
        nf = 0
        call add_point(pz + ln*f%z3, ln*f%z4, nf, fc, fh)
        call add_turn(pz, f%z3, f%z4, ln, nf, fc, fh)
        call level_rule(cx, cx%nmid, norm2(f%z4), nf, fc, fh, sm, wm, nm)
      end if
      mi(:, 1:nl, 1:cx%nc, 0:pt) = 0
      do j = 1, nm
        dz = f%z3 + sm(j)*f%z4
        dzn = norm2(dz)
        vs = -dot_product(pz, dz)/(dzn*dzn)
        d = norm2(pz + vs*dz)
        call pm_sinh_rule(cx%n, cx%nj, cx%ak*dzn, 0.0_dp, ln, vs, max(d/dzn, min_width), &
             norm2(pz + min(max(vs, 0.0_dp), ln)*dz).lt.near_on*dzn*ln, sv, wv, nk)

        ! Over the rules of v, th, o: mv(a, l, part) = int v^a (kernel, node l), mi(.., e)
        ! with th^e, mo(.., b) with o^b; powers vp(a, lane).
        mv(:, 1:nl, 1:cx%nc) = 0
        do k0 = 1, nk, strip
          ! Unused lanes repeat lane ns with weight 0.
          ns = min(strip, nk - k0 + 1)
          vv(:ns) = sv(k0:k0 + ns - 1)
          vv(ns + 1:) = vv(ns)
          ww(:ns) = wv(k0:k0 + ns - 1)
          ww(ns + 1:) = 0
          ww = wo(i)*wm(j)*ww
          if (f%middle) ww = ww*vv       ! Jacobian of x = v th
          zx = pz(1) + vv*dz(1)
          zy = pz(2) + vv*dz(2)
          zz = pz(3) + vv*dz(3)
          ! vec
          rz = sqrt(zx*zx + zy*zy + zz*zz)
          zn = zx*cx%nrm(1) + zy*cx%nrm(2) + zz*cx%nrm(3)
          call kernel_strip(cx, ns, rz, zn, ww, ms)
          vp(0, :) = 1
          vp(1, :) = vv
          vp(2, :) = vv*vv
          vp(3, :) = vp(2, :)*vv
          do ic = 1, cx%nc
            do ml = 1, nl
              ar = mv(:, ml, ic)
              do kk = 1, merge(strip/2, strip, ns.le.strip/2)
                ar = ar + vp(:, kk)*ms(kk, ml, ic)
              end do
              mv(:, ml, ic) = ar
            end do
          end do
        end do
        pw = 1
        do e = 0, pt
          mi(:, 1:nl, 1:cx%nc, e) = mi(:, 1:nl, 1:cx%nc, e) + pw*mv(:, 1:nl, 1:cx%nc)
          pw = pw*sm(j)
        end do
      end do
      pw = 1
      do b = 0, po
        mo(:, 1:nl, 1:cx%nc, 0:pt, b) = mo(:, 1:nl, 1:cx%nc, 0:pt, b) &
             + pw*mi(:, 1:nl, 1:cx%nc, 0:pt)
        pw = pw*o
      end do
    end do

    call add_shapes(cx, f, pa, px, mo, acc)

! Finished
    return
  end subroutine add_face


!=========================================================================================
! Adds the moments mo (eq:touch-mom) of face f times the shapes of both sides to acc.
! Alpha-side shapes are polynomials of degree pa in o; beta-side shapes of degree p in v
! and x, x = v th (cb4) or x = o (cb1), px = 0: no x.  tch_lag turns mo into moments of
! the Lagrange basis; shapes na, nb at its nodes o = b/p and (v, x) = (a, e)/p, e <= a.

  pure subroutine add_shapes(cx, f, pa, px, mo, acc)
    implicit none

! Parameters
    type(pair_tables), intent(in) :: cx
    type(face), intent(in) :: f
    integer, value :: pa, px
    real(dp), intent(in) :: mo(0:3, max_lagrange, 4, 0:3, 0:3)
    real(dp), intent(inout) :: acc(pm_max_shapes, pm_max_shapes, 4)

! Local variables
    real(dp) :: bl(3, max_eval), na(pm_max_shapes, max_eval), nb(pm_max_shapes, max_eval)
    real(dp) :: vb(pm_max_shapes, max_points), mn(pm_max_shapes, max_lagrange)
    real(dp) :: wl(max_lagrange), lo(0:3), cq(3)
    integer :: la(3, pm_max_shapes), lb(3, pm_max_shapes)
    integer :: a, b, e, ic, jj, kk, kn, ml, q, p, m, npt
    logical :: xo

    p = cx%p
    m = cx%m
    npt = cx%np
    la = merge(cx%lx, cx%ly, f%alpha_x)
    lb = merge(cx%ly, cx%lx, f%alpha_x)
    xo = any(abs(f%cb1).gt.0)

    ! Shapes at the lattice nodes: alpha side na, beta side nb.
    do b = 0, pa
      cq = f%ca0 + (b*one_over(p))*f%ca1
      do q = 1, npt
        bl(:, b*npt + q) = cx%bq(:, q) + cx%tp(q)*cq
      end do
    end do
    call local_shapes(p, m, la, (pa + 1)*npt, bl, na)
    kk = 0
    do a = 0, p
      do e = 0, min(a, px)
        cq = f%cb0 + (a*one_over(p))*f%cb3 &
             + (e*one_over(p))*(f%cb1 + f%cb4)
        do q = 1, npt
          bl(:, kk + q) = cx%bq(:, q) + cx%tp(q)*cq
        end do
        kk = kk + npt
      end do
    end do
    call local_shapes(p, m, lb, kk, bl, nb)

    do b = 0, pa
      ! Lagrange polynomial b in o: 1 if pa = 0.
      lo = [1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp]
      if (pa.gt.0) lo = tch_lag([1, 2, 4, 7], b*(b + 1)/2 + 1, pa)
      do ic = 1, cx%nc
        ! mn(kn, l): moment of v^(a - e) x^e times polynomial b, kn = a (a + 1)/2 + e + 1.
        mn(:, 1:cx%nl) = 0
        do a = 0, p
          do e = 0, min(a, px)
            kn = a*(a + 1)/2 + e + 1
            do ml = 1, cx%nl
              if (xo) then
                mn(kn, ml) = mo(a - e, ml, ic, 0, e)
              else
                mn(kn, ml) = sum(lo(0:pa)*mo(a, ml, ic, e, 0:pa))
              end if
            end do
          end do
        end do
        vb(:, 1:npt) = 0
        kk = 0
        do a = 0, p
          do e = 0, min(a, px)
            kn = a*(a + 1)/2 + e + 1
            do ml = 1, cx%nl
              wl(ml) = sum(tch_lag(1:m, kn, p)*mn(1:m, ml))
            end do
            do q = 1, npt
              vb(1:m, q) = vb(1:m, q) + (cx%wq(q)*wl(cx%mp(q)))*nb(1:m, kk + q)
            end do
            kk = kk + npt
          end do
        end do
        do q = 1, npt
          do jj = 1, m
            if (f%alpha_x) then
              acc(1:m, jj, ic) = acc(1:m, jj, ic) + vb(jj, q)*na(1:m, b*npt + q)
            else
              acc(1:m, jj, ic) = acc(1:m, jj, ic) + na(jj, b*npt + q)*vb(1:m, q)
            end if
          end do
        end do
      end do
    end do

! Finished
    return
  end subroutine add_shapes


!=========================================================================================
! t-moments ms(lane, l, part) of kernels against Lagrange basis at a strip of face points
! (parts: pair_tables); rz = |zp|, zn = zp.n', face weights ww.  First ns lanes active
! (others: rz, zn of lane ns, ww = 0); upper half not set if ns <= strip/2 and Taylor.
! Legendre moments l(d) = int_0^1 P_d(2t-1) e^(i kap t) dt, kap = k rz, r = 2i/kap:
!   real k, kap <= kap_tay in all lanes: Taylor series in i kap (eq:tay),
!     compile-time coefficients; even and odd terms in -kap^2 per lane;
!   |kap| < kap_tay: Miller backward recurrence l(d-1) = l(d+1) - (2d+1) r l(d) from
!     degree nd + 8 + |kap|/2 (largest such lane), rescaled past 1e100, normalised by
!     l(0) or l(1) (series below kap_series);
!   |kap| >= kap_tay: forward recurrence from l(0), l(1); no Miller if all lanes.

  pure subroutine kernel_strip(cx, ns, rz, zn, ww, ms)
    implicit none

! Parameters
    type(pair_tables), intent(in) :: cx
    integer, value :: ns
    real(dp), intent(in) :: rz(strip), zn(strip), ww(strip)
    real(dp), intent(out) :: ms(strip, max_lagrange, 4)

! Local variables
    real(dp), parameter :: big = 1.0e100_dp
    real(dp), dimension(strip) :: g, ak, kr, ki, er, ei, rr, ri, l0r, l0i, l1r, l1i, gz
    real(dp), dimension(strip) :: far, fai, fbr, fbi, fcr, fci, wr, wi, tr, ti
    real(dp) :: lr(strip, 0:max_legendre), li(strip, 0:max_legendre), akm
    real(dp), dimension(strip) :: s0r, s0i, s1r, s1i
    integer :: ml, d, ds, kk, nt
    logical :: sel(strip), fwd(strip), grd

    g = ww/(pi4*rz)
    ! k = 0: weights of the Gauss nodes.
    if (cx%stat) then
      do ml = 1, cx%nl
        ms(:, ml, 1) = cx%ga(0, ml)*g
        ms(:, ml, 2) = 0
        if (cx%wantc) ms(:, ml, 3) = cx%gc(0, ml)*(g*zn/rz**2)
        if (cx%wantc) ms(:, ml, 4) = 0
      end do
      return
    end if
    kr = cx%kr*rz
    ki = cx%ki*rz
    ak = cx%ak*rz
    akm = maxval(ak(1:ns))
    ! Taylor (real k).
    if (cx%ki.le.0.0_dp .and. cx%ki.ge.0.0_dp .and. akm.le.kap_tay) then
      nt = tch_ntay - 4*count(akm.le.kap_n)
      tr = -ak*ak
      call taylor_strip(cx%nl, nt, ns, tch_ta(:, :, cx%t), tr, g, kr*g, ms(:, :, 1:2))
      if (.not.cx%wantc) return
      gz = g*zn/rz**2
      call taylor_strip(cx%nl, nt, ns, tch_tu(:, :, cx%t), tr, gz, kr*gz, ms(:, :, 3:4))
      return
    end if
    call pm_eik(cx%k, rz, strip, er, ei)
    ! Closed l0, l1: r = 2i q, l0 = -i q (e - 1), l1 = -i q (e + 1 - 2 l0), q = 1/kap;
    ! below kap_series: series; below kap_zero: r = 0.
    tr = merge(1/max(ak*ak, tiny(1.0_dp)), 0.0_dp, ak.ge.kap_zero)
    rr = 2*ki*tr
    ri = 2*kr*tr
    l0r = 0.5_dp*(ri*ei - rr*(er - 1))
    l0i = -0.5_dp*(rr*ei + ri*(er - 1))
    wr = er + 1 - 2*l0r
    wi = ei - 2*l0i
    l1r = 0.5_dp*(ri*wi - rr*wr)
    l1i = -0.5_dp*(rr*wi + ri*wr)
    if (any(ak.lt.kap_series)) then
      ! Series, Horner over whole strip: 17 terms give tail < 1e-20; other lanes keep
      ! closed form.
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
      sel = ak.lt.kap_series
      l0r = merge(y0r, l0r, sel)
      l0i = merge(y0i, l0i, sel)
      l1r = merge(y1r, l1r, sel)
      l1i = merge(y1i, l1i, sel)
      end associate
    end if
    ! Miller.  Start degree from lanes below kap_tay; padding lanes repeat lane ns.
    fwd = ak.ge.kap_tay
    if (all(fwd)) then
      lr(:, 0:cx%nd) = 0
      li(:, 0:cx%nd) = 0
    else
      akm = maxval(merge(0.0_dp, ak, fwd))
      ds = cx%nd + 8 + ceiling(0.5_dp*akm)
      ! f(d-1) = f(d+1) - (2d+1) r f(d) from f(ds+1) = 0, f(ds) = 1; three steps per turn,
      ! rotating fa, fb, fc.  Lane past big scaled down with its stored values (only
      ! |kap| < kap_guard can get there).
      grd = any(ak(1:ns).ge.kap_zero .and. ak(1:ns).lt.kap_guard)
      far = 0
      fai = 0
      fbr = 1
      fbi = 0
      d = ds
      do while (d.ge.3)
        call miller(d, cx%nd, rr, ri, far, fai, fbr, fbi, fcr, fci, lr, li)
        call miller(d - 1, cx%nd, rr, ri, fbr, fbi, fcr, fci, far, fai, lr, li)
        call miller(d - 2, cx%nd, rr, ri, fcr, fci, far, fai, fbr, fbi, lr, li)
        d = d - 3
        if (.not.grd) cycle
        sel = abs(far).gt.big .or. abs(fai).gt.big
        if (any(sel)) then
          tr = merge(1/big, 1.0_dp, sel)
          far = far*tr
          fai = fai*tr
          fbr = fbr*tr
          fbi = fbi*tr
          do kk = max(d, 0), cx%nd
            lr(:, kk) = lr(:, kk)*tr
            li(:, kk) = li(:, kk)*tr
          end do
        end if
      end do
      if (d.eq.2) then
        call miller(2, cx%nd, rr, ri, far, fai, fbr, fbi, fcr, fci, lr, li)
        call miller(1, cx%nd, rr, ri, fbr, fbi, fcr, fci, far, fai, lr, li)
      else if (d.eq.1) then
        call miller(1, cx%nd, rr, ri, far, fai, fbr, fbi, fcr, fci, lr, li)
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
      do d = 0, cx%nd
        tr = lr(:, d)
        lr(:, d) = qr*tr - qi*li(:, d)
        li(:, d) = qr*li(:, d) + qi*tr
      end do
      end associate
    end if
    if (any(fwd)) then
      ! Forward: l(d+1) = l(d-1) + (2d+1) r l(d) from l(0), l(1); lanes >= kap_tay.
      far = l0r
      fai = l0i
      fbr = l1r
      fbi = l1i
      lr(:, 0) = merge(far, lr(:, 0), fwd)
      li(:, 0) = merge(fai, li(:, 0), fwd)
      lr(:, 1) = merge(fbr, lr(:, 1), fwd)
      li(:, 1) = merge(fbi, li(:, 1), fwd)
      do d = 1, cx%nd - 1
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
    ! kap = 0: l0 = 1 + i kap/2, l1 = i kap/6.
    if (any(ak.lt.kap_zero)) then
      do kk = 1, strip
        if (ak(kk).ge.kap_zero) cycle
        lr(kk, 0:cx%nd) = 0
        li(kk, 0:cx%nd) = 0
        lr(kk, 0) = 1 - 0.5_dp*ki(kk)
        li(kk, 0) = 0.5_dp*kr(kk)
        lr(kk, 1) = -ki(kk)/6
        li(kk, 1) = kr(kk)/6
      end do
    end if
    ! ma = s0 g; if wanted mc = (s1 - i kap s0) g zn/rz^2; per Lagrange node.
    if (cx%wantc) gz = g*zn/rz**2
    do ml = 1, cx%nl
      s0r = 0
      s0i = 0
      do d = 0, cx%nd
        ! vec
        s0r = s0r + lr(:, d)*cx%ga(d, ml)
        s0i = s0i + li(:, d)*cx%ga(d, ml)
      end do
      ms(:, ml, 1) = s0r*g
      ms(:, ml, 2) = s0i*g
      if (.not.cx%wantc) cycle
      s1r = 0
      s1i = 0
      do d = 0, cx%nd
        ! vec
        s1r = s1r + lr(:, d)*cx%gc(d, ml)
        s1i = s1i + li(:, d)*cx%gc(d, ml)
      end do
      ms(:, ml, 3) = (s1r + kr*s0i + ki*s0r)*gz
      ms(:, ml, 4) = (s1i - kr*s0r + ki*s0i)*gz
    end do

! Finished
    return
  end subroutine kernel_strip


!=========================================================================================
! Taylor t-moments: ms(:, l, 1) = gr sum_j tab(1 + 2 j, l) t^j, ms(:, l, 2) = gi sum_j
! tab(2 + 2 j, l) t^j, t = -kap^2, terms to tab(nt + 1); lanes in fours, upper four not
! set if ns <= 4.

  pure subroutine taylor_strip(nl, nt, ns, tab, t, gr, gi, ms)
    implicit none

! Parameters
    integer, value :: nl, nt, ns
    real(dp), intent(in) :: tab(tch_ntay + 1, max_lagrange)
    real(dp), intent(in), dimension(strip) :: t, gr, gi
    real(dp), intent(inout) :: ms(strip, max_lagrange, 2)

! Local variables
    real(dp), dimension(4) :: xr, xi, t4
    integer :: ml, kk, d

    do ml = 1, nl
      do kk = 1, ns, 4
        xr = tab(nt, ml)
        xi = tab(nt + 1, ml)
        t4 = t(kk:kk + 3)
        do d = nt - 2, 1, -2
          xr = xr*t4 + tab(d, ml)
          xi = xi*t4 + tab(d + 1, ml)
        end do
        ms(kk:kk + 3, ml, 1) = xr*gr(kk:kk + 3)
        ms(kk:kk + 3, ml, 2) = xi*gi(kk:kk + 3)
      end do
    end do

! Finished
    return
  end subroutine taylor_strip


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
! Feature of |a + s b| in s on [0, 1]: complex zero fc + i fh.

  pure subroutine add_point(a, b, nf, fc, fh)
    implicit none

! Parameters
    real(dp), intent(in) :: a(3), b(3)
    integer, intent(inout) :: nf
    real(dp), intent(inout) :: fc(8), fh(8)

! Local variables
    real(dp) :: bb, c

    bb = dot_product(b, b)
    if (bb.le.tiny(1.0_dp)) return
    c = -dot_product(a, b)/bb
    nf = nf + 1
    fc(nf) = c
    fh(nf) = max(norm2(a + c*b)/sqrt(bb), min_width)

! Finished
    return
  end subroutine add_point


!=========================================================================================
! Feature of the distance of 0 to line a + s b + v g; kept if the foot there is on
! 0 <= v <= len - lcol s.

  pure subroutine add_line(a, b, g, len, lcol, nf, fc, fh)
    implicit none

! Parameters
    real(dp), intent(in) :: a(3), b(3), g(3)
    real(dp), value :: len, lcol
    integer, intent(inout) :: nf
    real(dp), intent(inout) :: fc(8), fh(8)

! Local variables
    real(dp) :: ag(3), bg(3), bb, c, s, v, q(3)

    ag = cross3(a, g)
    bg = cross3(b, g)
    bb = dot_product(bg, bg)
    if (bb.le.par_eps**2*dot_product(b, b)*dot_product(g, g)) return
    c = -dot_product(ag, bg)/bb
    s = min(max(c, 0.0_dp), 1.0_dp)
    q = a + s*b
    v = -dot_product(q, g)/dot_product(g, g)
    if (v.lt.-foot_tol .or. v.gt.len - lcol*s + foot_tol) return
    nf = nf + 1
    fc(nf) = c
    fh(nf) = max(norm2(ag + c*bg)/sqrt(bb), min_width)

! Finished
    return
  end subroutine add_line


!=========================================================================================
! Feature of the distance of 0 to line p + v (g + s h); kept if the foot there is on
! 0 <= v <= ln.

  pure subroutine add_turn(p, g, h, ln, nf, fc, fh)
    implicit none

! Parameters
    real(dp), intent(in) :: p(3), g(3), h(3)
    real(dp), value :: ln
    integer, intent(inout) :: nf
    real(dp), intent(inout) :: fc(8), fh(8)

! Local variables
    real(dp) :: ag(3), bg(3), bb, c, s, v, q(3)

    ag = cross3(p, g)
    bg = cross3(p, h)
    bb = dot_product(bg, bg)
    if (bb.le.par_eps**2*dot_product(p, p)*dot_product(h, h)) return
    c = -dot_product(ag, bg)/bb
    s = min(max(c, 0.0_dp), 1.0_dp)
    q = g + s*h
    v = -dot_product(p, q)/dot_product(q, q)
    if (v.le.0 .or. v.gt.ln*(1 + foot_tol)) return
    nf = nf + 1
    fc(nf) = c
    fh(nf) = max(norm2(ag + c*bg)/sqrt(bb), min_width)

! Finished
    return
  end subroutine add_turn


!=========================================================================================
! Rule s, ws on [0, 1], base order n, oscillation points for phase |k| dzn per unit.
! Features (complex zeros fc + i fh) by distance to [0, 1]; one is kept if nearer than
! near_f and its map is not covered by a kept one: distance < cover x separation.  One
! sinh map per kept feature, cut midway between neighbours; none kept: plain rule.

  pure subroutine level_rule(cx, n, dzn, nf, fc, fh, s, ws, nk)
    implicit none

! Parameters
    type(pair_tables), intent(in) :: cx
    integer, value :: n, nf
    real(dp), value :: dzn
    real(dp), intent(in) :: fc(8), fh(8)
    real(dp), intent(out) :: s(max_gauss), ws(max_gauss)
    integer, intent(out) :: nk

! Local variables
    real(dp) :: x(8), d(8), xk, lo, hi
    integer :: kept(8), nq, i, j, k, np
    logical :: ok, used(8)

    do i = 1, nf
      x(i) = min(max(fc(i), 0.0_dp), 1.0_dp)
      d(i) = sqrt((fc(i) - x(i))**2 + fh(i)**2)
    end do
    used = .false.
    nq = 0
    do i = 1, nf
      k = 0
      do j = 1, nf
        if (used(j)) cycle
        if (k.eq.0) k = j
        if (d(j).lt.d(k)) k = j
      end do
      used(k) = .true.
      if (d(k).ge.near_f) exit
      ok = .true.
      do j = 1, nq
        ok = ok .and. d(k).lt.cover*abs(x(k) - x(kept(j)))
      end do
      if (.not.ok) cycle
      ! Insert by position.
      nq = nq + 1
      do j = nq, 2, -1
        if (x(kept(j - 1)).le.x(k)) exit
        kept(j) = kept(j - 1)
      end do
      kept(j) = k
    end do
    nk = 0
    if (nq.eq.0) then
      call pm_sinh_rule(n, cx%nj, cx%ak*dzn, 0.0_dp, 1.0_dp, 0.0_dp, 1.0_dp, .false., &
           s, ws, nk)
      return
    end if
    lo = 0
    do i = 1, nq
      k = kept(i)
      hi = 1
      if (i.lt.nq) then
        xk = x(kept(i + 1))
        hi = 0.5_dp*(x(k) + xk)
      end if
      call pm_sinh_rule(n, cx%nj, cx%ak*dzn, lo, hi, fc(k), fh(k), .true., s(nk + 1:), &
           ws(nk + 1:), np)
      nk = nk + np
      lo = hi
    end do

! Finished
    return
  end subroutine level_rule


!=========================================================================================
! Order-p shapes v(j, q) at local barycentric points bl(:, q); lab(:, j) = node j
! exponents at local vertices.  Own form of pm_shape_eval: other rounding, do not merge.

  pure subroutine local_shapes(p, m, lab, npt, bl, v)
    implicit none

! Parameters
    integer, value :: p, m
    integer, intent(in) :: lab(3, pm_max_shapes)
    integer, value :: npt
    real(dp), intent(in) :: bl(3, max_eval)
    real(dp), intent(out) :: v(pm_max_shapes, max_eval)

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

end module pm_touch
