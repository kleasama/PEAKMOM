! Galerkin moments of touching triangle pairs (self, common edge, common vertex) for the
! kernel g = e^(ikR)/(4 pi R).  Pyramid maps x - y = t zp, zp on a face of the pair,
! cancel 1/R and (x - y).n'/R^3 in the radial t, whose moments are exact.  The face levels
! use panelled Gauss-Legendre rules, sinh-mapped about the closest approach of each face
! to 0 and split where the closest point of the level below changes regime (a kink of
! the integrand), and the inner level integrates the shapes exactly through the moments
! of the kernel in its variable.

module pm_touch
! Constants
  use pm_kinds, only: dp, pi4
! Interfaces
  use pm_quadrature, only: pm_gauss_1d, pm_tri_dunavant, pm_sinh_rule, pm_sinh_interval
  use pm_shapes, only: pm_shape_nodes, pm_max_shapes
  use pm_geom, only: cross3
  use pm_far, only: pm_eik

  implicit none

! Declare all entities private by default.
  private

! Declare the public entities.
  public :: pm_touch_tri
  public :: pm_touch_edge

! Constant definitions
! Largest base order, oscillation points per panel, points of a level (five pieces, each
! halved), points of an inner strip.
  integer, parameter :: max_order = 32
  integer, parameter :: max_extra = 16
  integer, parameter :: max_gauss = 10*pm_sinh_interval
  integer, parameter :: strip = 8
  integer, parameter :: max_lagrange = 7
  integer, parameter :: max_simplex = 12
  integer, parameter :: max_points = max_lagrange*max_simplex
  integer, parameter :: max_legendre = 8
  real(dp), parameter :: near_ratio = 0.5_dp
  real(dp), parameter :: min_width = 1.0e-15_dp
  real(dp), parameter :: brk_eps = 1.0e-6_dp
  real(dp), parameter :: par_eps = 1.0e-8_dp
  ! Miller's recurrence: a lane past big is scaled by 1/big.  Start degree for the largest
  ! |kap| = a of the strip's Miller lanes and the top degree nd: ds = min(max(ds_a(1) +
  ! ds_a(2) a, nd + ds_a(3) + a), max(ds_b(1), nd + ds_b(2)) + ds_b(3) a); lanes with
  ! a >= kap_fwd(1) nd + kap_fwd(2) take the forward recurrence.  Either leaves l(0..nd)
  ! within 2e-15 of the larger of l(0), l(1) at any arg kap (measured against the exact
  ! moments for nd 2..8; nd + 8 + a/2 left up to 4e-8 for a from 8 to 2 nd + 40).
  real(dp), parameter :: big = 1.0e100_dp
  real(dp), parameter :: ds_a(3) = [6.0_dp, 1.5_dp, 1.5_dp]
  real(dp), parameter :: ds_b(3) = [10.0_dp, 3.0_dp, 0.75_dp]
  real(dp), parameter :: kap_fwd(2) = [3.0_dp, 4.0_dp]
  real(dp), parameter :: bary1(3) = [1.0_dp, 0.0_dp, 0.0_dp]
  real(dp), parameter :: bary2(3) = [0.0_dp, 1.0_dp, 0.0_dp]
  real(dp), parameter :: bary3(3) = [0.0_dp, 0.0_dp, 1.0_dp]
  real(dp), parameter :: zero3(3) = 0.0_dp
  real(dp), parameter :: one_over(3) = [1.0_dp, 0.5_dp, 1.0_dp/3]
  ! Series of l0 = sum z^d/(d + 1)! and of l1 = sum d z^d/(d + 2)!, z = i kap.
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
    ! Shape order p with m shapes, nl Lagrange nodes in t, np tensor points, Legendre
    ! degree nd, base Gauss-Legendre orders n and nmid (middle levels), up to nj
    ! oscillation points more.
    integer :: p, m, nl, np, nd, n, nmid, nj
    ! Shape exponents at the local vertices of x and y; Lagrange node of each point.
    integer :: lx(3, pm_max_shapes), ly(3, pm_max_shapes), mp(max_points)
    ! Tensor points with local barycentrics bq = (1 - t) mu, tp = t and the weight wq of
    ! mu.
    real(dp) :: bq(3, max_points), tp(max_points), wq(max_points)
    ! t-weights of the A and C kernels per Legendre degree and Lagrange node.
    real(dp) :: ga(0:max_legendre, max_lagrange), gc(0:max_legendre, max_lagrange)
    ! Unit normal n' of ps, k = kr + i ki and |k|.
    real(dp) :: nrm(3), kr, ki, ak
    complex(dp) :: k
    ! stat: k = 0; wantc: C moments wanted.
    logical :: stat, wantc
  end type pair_tables

  type face
    ! Face zp = z0 + o z1 + v (z3 + th z4) in the outer o, middle th and inner v; local
    ! barycentrics (1 - t) mu + t c, mu on the shared simplex, with c = ca0 + o ca1 on the
    ! alpha side (x when ax) and c = cb0 + o cb1 + v (cb3 + th cb4) on the beta side.
    logical :: ax
    ! Outer level kout: 0 none (o = 0), 2 for zp = z0 + o z1 + v z3, 3 with middle level;
    ! kmid = 1 with a middle level, jp = 1 with the Jacobian v, lcol = 1 for v <= 1 - o.
    integer :: kout, kmid, jp, lcol
    real(dp), dimension(3) :: ca0, ca1, cb0, cb1, cb3, cb4, z0, z1, z3, z4
  end type face

contains

!=========================================================================================
! A_ij = int_T N_i int_T' g N_j and C_ij = int_T N_i int_T' dg/dn' N_j for T = pt and
! T' = ps sharing at least one vertex by exact coordinate equality; n is the base
! Gauss-Legendre order.  C is zero unless want_c, and for T = T'.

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
      ! Self: edges e1, e2 from vertex 1, both sides in the vertex order of pt.
      ix = [1, 2, 3]
      e(:, 1) = pt(:, 2) - pt(:, 1)
      e(:, 2) = pt(:, 3) - pt(:, 1)
      call setup(p, k, n, 0, 2, 2, dmax, ix, ix, .false., cx)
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
      ! Common edge: local vertices 1, 2 shared; from vertex 1, e1 along the edge and e2,
      ! e3 to the opposite vertices of pt and ps.
      ix = [it(1), it(2), 6 - it(1) - it(2)]
      iy = [js(1), js(2), 6 - js(1) - js(2)]
      e(:, 1) = pt(:, ix(2)) - pt(:, ix(1))
      e(:, 2) = pt(:, ix(3)) - pt(:, ix(1))
      e(:, 3) = ps(:, iy(3)) - pt(:, ix(1))
      call setup(p, k, n, 1, 1, 1, dmax, ix, iy, want_c, cx)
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
      ! Common vertex: local vertex 1 shared, edges e1, e2 of pt and e3, e4 of ps.
      ix = [it(1), mod(it(1), 3) + 1, mod(it(1) + 1, 3) + 1]
      iy = [js(1), mod(js(1), 3) + 1, mod(js(1) + 1, 3) + 1]
      e(:, 1) = pt(:, ix(2)) - pt(:, ix(1))
      e(:, 2) = pt(:, ix(3)) - pt(:, ix(1))
      e(:, 3) = ps(:, iy(2)) - pt(:, ix(1))
      e(:, 4) = ps(:, iy(3)) - pt(:, ix(1))
      call setup(p, k, n, 2, 0, 0, dmax, ix, iy, want_c, cx)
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
      ! Shape j of ps is shape jj of pt; the faces cover half of T x T, A = acc + acc^T.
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
! B_ij = int_(edge l of pt) N_i int_ps g N_j, arc length on the edge opposite vertex l,
! for an edge sharing at least one endpoint with a vertex of ps; n is the base order.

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
      ! Both endpoints shared: from the first, e1 along the edge and e3 to the third
      ! vertex of ps.
      ix = [ia, ib, l]
      iy = [ja, jb, 6 - ja - jb]
      e(:, 1) = pt(:, ib) - pt(:, ia)
      e(:, 3) = ps(:, iy(3)) - pt(:, ia)
      call setup(p, k, n, 0, 1, 1, dmax, ix, iy, .false., cx)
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
      ! One shared endpoint: e1 the edge from it, e3, e4 the edges of ps from it.
      i0 = merge(ia, ib, ja.gt.0)
      i1 = merge(ib, ia, ja.gt.0)
      j0 = max(ja, jb)
      ix = [i0, i1, l]
      iy = [j0, mod(j0, 3) + 1, mod(j0 + 1, 3) + 1]
      e(:, 1) = pt(:, i1) - pt(:, i0)
      e(:, 3) = ps(:, iy(2)) - pt(:, i0)
      e(:, 4) = ps(:, iy(3)) - pt(:, i0)
      call setup(p, k, n, 1, 0, 0, dmax, ix, iy, .false., cx)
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
! Tables of one pair: the orders (base n, middle levels nmid, up to nj oscillation points
! for the pair diameter dmax), Lagrange nodes in t, Legendre coefficients of
! t^ka (1-t)^kb L_m(t) (C kernel t^(ka-1); k = 0: p+2 Gauss nodes and weights), the
! shared-simplex rule of dimension sdim and the shape exponents at the local vertices
! ix, iy.

  pure subroutine setup(p, k, n, ka, kb, sdim, dmax, ix, iy, wantc, c)
    implicit none

! Parameters
    integer, value :: p
    complex(dp), value :: k
    integer, value :: n, ka, kb, sdim
    real(dp), value :: dmax
    integer, intent(in) :: ix(3), iy(3)
    logical, value :: wantc
    type(pair_tables), intent(out) :: c

! Local variables
    real(dp) :: tl(max_lagrange), wl(max_lagrange), xg(max_legendre + 1)
    real(dp) :: wg(max_legendre + 1), leg(0:max_legendre), mu(3, max_simplex)
    real(dp) :: wmu(max_simplex), xq(4), wxq(4), lag
    integer :: abc(3, pm_max_shapes), st, rd, nqt, it, ml, j, q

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
    c%ga = 0
    c%gc = 0
    c%nl = merge(p + 2, 2*p + 1, c%stat)
    call pm_gauss_1d(c%nl, tl, wl, st)
    if (c%stat) then
      c%nd = 0
      c%ga(0, 1:c%nl) = wl(1:c%nl)*tl(1:c%nl)**ka*(1 - tl(1:c%nl))**kb
      if (ka.gt.0) c%gc(0, 1:c%nl) = wl(1:c%nl)*tl(1:c%nl)**(ka - 1)*(1 - tl(1:c%nl))**kb
    else
      ! ga(j, ml) = (2j+1) int_0^1 t^ka (1-t)^kb L_ml(t) P_j(2t-1) dt with nd + 1 nodes.
      c%nd = ka + kb + c%nl - 1
      call pm_gauss_1d(c%nd + 1, xg, wg, st)
      do it = 1, c%nd + 1
        leg(0) = 1
        leg(1) = 2*xg(it) - 1
        do j = 1, c%nd - 1
          leg(j + 1) = ((2*j + 1)*leg(1)*leg(j) - j*leg(j - 1))/(j + 1)
        end do
        do ml = 1, c%nl
          lag = wg(it)*(1 - xg(it))**kb
          do j = 1, c%nl
            if (j.ne.ml) lag = lag*(xg(it) - tl(j))/(tl(ml) - tl(j))
          end do
          do j = 0, c%nd
            c%ga(j, ml) = c%ga(j, ml) + (2*j + 1)*lag*xg(it)**ka*leg(j)
            if (ka.gt.0) c%gc(j, ml) = c%gc(j, ml) + (2*j + 1)*lag*xg(it)**(ka - 1)*leg(j)
          end do
        end do
      end do
    end if
    select case (sdim)
    case (0)
      nqt = 1
      mu(:, 1) = bary1
      wmu(1) = 1
    case (1)
      nqt = p + 1
      call pm_gauss_1d(nqt, xq, wxq, st)
      mu(1, 1:nqt) = 1 - xq(1:nqt)
      mu(2, 1:nqt) = xq(1:nqt)
      mu(3, 1:nqt) = 0
      wmu(1:nqt) = wxq(1:nqt)
    case default
      call pm_tri_dunavant(2*p, rd, nqt, mu, wmu, st)
      wmu(1:nqt) = 0.5_dp*wmu(1:nqt)
    end select
    c%np = 0
    do q = 1, nqt
      do ml = 1, c%nl
        c%np = c%np + 1
        c%bq(:, c%np) = (1 - tl(ml))*mu(:, q)
        c%tp(c%np) = tl(ml)
        c%wq(c%np) = wmu(q)
        c%mp(c%np) = ml
      end do
    end do
! Finished
    return
  end subroutine setup


!=========================================================================================
! Adds face f to acc (A) and ccc (C): alpha-side shapes (outer o only) times the inner
! sums against the beta-side shapes.  The rules in o and th are panelled Gauss-Legendre,
! sinh-mapped about the closest approach of the face image to 0 and, when that approach
! is near, split where the closest point of the inner ray leaves an end (a kink), each
! piece about the nearest of that approach, the kinks and the least distance of the far
! end v = ln of the inner rays (the feature of the integrated level when the two
! triangles run side by side and the near ridge crosses the far end; the widths are the
! distances over the end's speed); in the inner v the beta-side shapes are polynomials,
! integrated exactly against the v-moments of the kernel over the same rule.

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
    real(dp) :: na(pm_max_shapes, max_points), cf(0:3, pm_max_shapes)
    real(dp) :: a0(3, 3, max_points), p0(0:3, 3, max_points)
    real(dp) :: ca(3), cb0(3), cb3(3), pz(3), dz(3), zp(3), b1(3)
    real(dp) :: rz(strip), zn(strip), ww(strip), vv(strip), brk(4), hb(4)
    real(dp) :: sl(strip, 0:3, 0:max_legendre, 6)
    real(dp) :: o, s0, v0, d, rate, ln, vs, dzn, z33, z34, te, he, re, w
    logical :: on
    complex(dp) :: va(pm_max_shapes, max_points), vc(pm_max_shapes, max_points)
    complex(dp) :: mv(0:3, max_lagrange), mcv(0:3, max_lagrange), mik
    real(dp) :: tl(0:max_legendre, 6)
    integer :: la(3, pm_max_shapes), lb(3, pm_max_shapes)
    integer :: i, j, k0, kk, q, jj, e, ns, no, nm, nk, m, npt, nb, ml, nsl
    logical :: fixa

    m = c%m
    npt = c%np
    nsl = merge(6, 2, c%wantc)
    mik = cmplx(c%ki, -c%kr, dp)
    if (f%ax) then
      la = c%lx
      lb = c%ly
    else
      la = c%ly
      lb = c%lx
    end if

    ! Outer rule; the sinh width is the closest distance over its growth rate in o.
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
      on = d.lt.near_ratio*max(norm2(f%z1), norm2(f%z3))
      ! Kinks: the closest point of the inner ray leaves v = 0 or v = 1 - lcol o.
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
           d.lt.near_ratio*max(norm2(f%z1), norm2(f%z3), norm2(f%z3 + f%z4)), .false., &
           norm2(f%z1), 0, brk, so, wo, no)
    end select

    ! With ca1 = 0 the alpha-side shapes are fixed and va, vc sum over all outer nodes.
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
      do q = 1, npt
        call v_base(c%p, c%bq(:, q) + c%tp(q)*cb0, a0(:, :, q), p0(:, :, q))
      end do
      ln = 1 - f%lcol*o
      nm = 1
      sm(1) = 0
      wm(1) = 1
      if (f%kmid.eq.1) then
        call closest_patch(pz, f%z3, f%z3 + f%z4, .true., s0, v0, d, e)
        rate = max(s0 + v0, 1.0e-3_dp)*norm2(f%z4)
        on = d.lt.near_ratio*max(norm2(f%z3), norm2(f%z3 + f%z4))
        ! Kinks: the closest point of the inner ray z3 + th z4 leaves v = 0 or v = ln.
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
             norm2(pz + min(max(vs, 0.0_dp), ln)*dz).lt.near_ratio*dzn*ln, .false., dzn, &
             0, brk, sv, wv, nk)

        ! v-moments of the Legendre moments over the rule, by lane (kernel_strip).
        w = wo(i)*wm(j)
        do k0 = 1, nk, strip
          ns = min(strip, nk - k0 + 1)
          do kk = 1, ns
            vv(kk) = sv(k0 + kk - 1)
            zp = pz + vv(kk)*dz
            rz(kk) = sqrt(dot_product(zp, zp))
            if (c%wantc) zn(kk) = dot_product(zp, c%nrm)
            ww(kk) = w*wv(k0 + kk - 1)
          end do
          if (f%jp.eq.1) ww(1:ns) = ww(1:ns)*vv(1:ns)
          vv(ns + 1:) = 0
          zn(ns + 1:) = 0
          ww(ns + 1:) = 0
          rz(ns + 1:) = rz(ns)
          call kernel_strip(c, ns, k0.eq.1, rz, zn, ww, vv, sl)
        end do

        ! Lagrange contraction of the v-moments L, sl summed over the lanes:
        ! mv(e, ml) = sum_d ga(d, ml) L(e, d, 1:2) and, wanted,
        ! mcv(e, ml) = sum_d gc(d, ml) L(e, d, 3:4) - i k ga(d, ml) L(e, d, 5:6).
        do e = 0, c%p
          tl(0:c%nd, 1:nsl) = sum(sl(:, e, 0:c%nd, 1:nsl), 1)
          do ml = 1, c%nl
            mv(e, ml) = cmplx(dot_product(c%ga(0:c%nd, ml), tl(0:c%nd, 1)), &
                 dot_product(c%ga(0:c%nd, ml), tl(0:c%nd, 2)), dp)
            if (.not.c%wantc) cycle
            mcv(e, ml) = cmplx(dot_product(c%gc(0:c%nd, ml), tl(0:c%nd, 3)), &
                 dot_product(c%gc(0:c%nd, ml), tl(0:c%nd, 4)), dp) + &
                 mik*cmplx(dot_product(c%ga(0:c%nd, ml), tl(0:c%nd, 5)), &
                 dot_product(c%ga(0:c%nd, ml), tl(0:c%nd, 6)), dp)
          end do
        end do

        ! Beta-side shapes at bl = b0 + v b1 as polynomials cf in v, contracted with mv.
        do q = 1, npt
          b1 = c%tp(q)*cb3
          call v_shapes(c%p, m, lb, a0(:, :, q), p0(:, :, q), b1, cf)
          do jj = 1, m
            va(jj, q) = va(jj, q) + sum(cf(0:c%p, jj)*mv(0:c%p, c%mp(q)))
            if (c%wantc) vc(jj, q) = vc(jj, q) + sum(cf(0:c%p, jj)*mcv(0:c%p, c%mp(q)))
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
! Adds to sl the v-moments of the t-moments of a strip of face points at v = vv, the first
! ns lanes active, with rz = |zp|, zn = zp.n' and the face weights ww (unused lanes: rz of
! lane ns, ww = 0, vv = 0; strip_moments): the Legendre moments l(d) = int_0^1 P_d(2t-1)
! e^(i kap t) dt, kap = k rz, in real and imaginary strips.  Lanes with |kap| below kap_fwd take
! Miller's backward recurrence l(d-1) = l(d+1) - (2d+1) (2i/kap) l(d) from the degree
! ds of the largest such lane (ds_a, ds_b), rescaled when it grows past big, normalised
! by l(0) or l(1) (Taylor series for |kap| < 1/2), for real k as one real recurrence
! (miller_real); the lanes at or above kap_fwd take the
! forward recurrence from l(0) and l(1), stable while d < |kap|/2 and nd steps long.

  pure subroutine kernel_strip(c, ns, first, rz, zn, ww, vv, sl)
    implicit none

! Parameters
    type(pair_tables), intent(in) :: c
    integer, value :: ns
    logical, value :: first
    real(dp), intent(in) :: rz(strip), zn(strip), ww(strip), vv(strip)
    real(dp), intent(inout) :: sl(strip, 0:3, 0:max_legendre, 6)

! Local variables
    real(dp), dimension(strip) :: g, ak, kr, ki, er, ei, rr, ri, l0r, l0i, l1r, l1i, gz
    real(dp), dimension(strip) :: far, fai, fbr, fbi, fcr, fci, wr, wi, tr, ti
    real(dp) :: lr(strip, 0:max_legendre), li(strip, 0:max_legendre), akm, kfwd
    integer :: d, ds, kk
    logical :: sel(strip), fwd(strip), grd

    g = ww/(pi4*rz)
    if (c%wantc) gz = g*zn/rz**2
    if (c%stat) then
      lr(:, 0) = 1
      li(:, 0) = 0
      call strip_moments(c, first, vv, rz, g, gz, lr, li, sl)
      return
    end if
    kr = c%kr*rz
    ki = c%ki*rz
    ak = c%ak*rz
    call pm_eik(c%k, rz, strip, er, ei)
    ! r = 2i q, l0 = -i q (e - 1), l1 = -i q (e + 1 - 2 l0) with q = 1/kap; lanes with
    ! |kap| < 1/2 take the Taylor series of l0, l1, lanes below 1e-10 r = 0.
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
      ! Horner over the whole strip at once: 17 terms leave the tail of a lane with
      ! |kap| < 1/2 below 1e-20, and the lanes at or above 1/2 keep the closed form; the
      ! recurrence triple below is free until then.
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
    ! The start degree from the active lanes below kap_fwd; padding lanes repeat lane ns.
    kfwd = kap_fwd(1)*c%nd + kap_fwd(2)
    fwd = .false.
    fwd(1:ns) = ak(1:ns).ge.kfwd
    akm = 0
    do kk = 1, ns
      if (.not.fwd(kk)) akm = max(akm, ak(kk))
    end do
    ds = ceiling(min(max(ds_a(1) + ds_a(2)*akm, c%nd + ds_a(3) + akm), &
         max(ds_b(1), c%nd + ds_b(2)) + ds_b(3)*akm))
    ! Complex k: f(d-1) = f(d+1) - (2d+1) r f(d) from f(ds+1) = 0, f(ds) = 1, three
    ! steps per turn rotating the roles of fa, fb, fc; a lane past big is scaled down with
    ! what it stored (only lanes with |kap| < 0.02 can get there within the steps of ds).
    grd = any(ak(1:ns).ge.1.0e-10_dp .and. ak(1:ns).lt.0.02_dp)
    if (abs(c%ki).le.0.0_dp) then
      call miller_real(ds, c%nd, grd, ri, l0r, l0i, l1r, l1i, lr, li)
    else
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
      ! Scale every lane by w/l(d) at the degree d = 0 or 1 of the larger |l|; er, ei are
      ! spent.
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
    end if
    if (any(fwd)) then
      ! l(d+1) = l(d-1) + (2d+1) r l(d) from l(0), l(1), for the lanes at or above kap_fwd.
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
    call strip_moments(c, first, vv, rz, g, gz, lr, li, sl)

! Finished
    return
  end subroutine kernel_strip


!=========================================================================================
! v-moments by lane of the Legendre moments lr + i li of a strip: sl(:, e, d, 1:2) gets
! v^e g l(d) and, with C, sl(:, e, d, 3:4) v^e gz l(d) and sl(:, e, d, 5:6) v^e gz rz l(d)
! (A = g s0, C = gz (s1 - i k rz s0) with s0, s1 the sums of l(d) against ga and gc).

  pure subroutine strip_moments(c, first, vv, rz, g, gz, lr, li, sl)
    implicit none

! Parameters
    type(pair_tables), intent(in) :: c
    logical, value :: first
    real(dp), intent(in), dimension(strip) :: vv, rz, g, gz
    real(dp), intent(in) :: lr(strip, 0:max_legendre), li(strip, 0:max_legendre)
    real(dp), intent(inout) :: sl(strip, 0:3, 0:max_legendre, 6)

! Local variables
    real(dp), dimension(strip) :: wa, wc, wk
    integer :: e, d

    wa = g
    do e = 0, c%p
      if (first) then
        do d = 0, c%nd
          sl(:, e, d, 1) = wa*lr(:, d)
          sl(:, e, d, 2) = wa*li(:, d)
        end do
      else
        do d = 0, c%nd
          sl(:, e, d, 1) = sl(:, e, d, 1) + wa*lr(:, d)
          sl(:, e, d, 2) = sl(:, e, d, 2) + wa*li(:, d)
        end do
      end if
      wa = wa*vv
    end do
    if (.not.c%wantc) return
    wc = gz
    wk = gz*rz
    do e = 0, c%p
      if (first) then
        do d = 0, c%nd
          sl(:, e, d, 3) = wc*lr(:, d)
          sl(:, e, d, 4) = wc*li(:, d)
          sl(:, e, d, 5) = wk*lr(:, d)
          sl(:, e, d, 6) = wk*li(:, d)
        end do
      else
        do d = 0, c%nd
          sl(:, e, d, 3) = sl(:, e, d, 3) + wc*lr(:, d)
          sl(:, e, d, 4) = sl(:, e, d, 4) + wc*li(:, d)
          sl(:, e, d, 5) = sl(:, e, d, 5) + wk*lr(:, d)
          sl(:, e, d, 6) = sl(:, e, d, 6) + wk*li(:, d)
        end do
      end if
      wc = wc*vv
      wk = wk*vv
    end do

! Finished
    return
  end subroutine strip_moments


!=========================================================================================
! One step of Miller's recurrence over the lanes, fc = fa - (2d+1) r fb (r = rr + i ri),
! stored as the moment of degree d - 1 when that is at most nd.

  pure subroutine miller(d, nd, rr, ri, far, fai, fbr, fbi, fcr, fci, lr, li)
    implicit none

! Parameters
    integer, value :: d, nd
    real(dp), intent(in), dimension(strip) :: rr, ri, far, fai, fbr, fbi
    real(dp), intent(out), dimension(strip) :: fcr, fci
    real(dp), intent(inout) :: lr(strip, 0:max_legendre), li(strip, 0:max_legendre)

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
! Miller's recurrence and the normalisation of kernel_strip for real k (r = i ri): l(d) is
! real for even ds - d and imaginary for odd, so its nonzero part u(d) runs one real
! recurrence u(d-1) = u(d+1) -+ (2d+1) ri u(d) from u(ds+1) = 0, u(ds) = 1, rescaled past
! big where the complex one is (miller_scale); lr + i li = l(d) w/l(d0), d0 = 0 or 1 of
! the larger |w|, w = l0 or l1.  The operations of the complex recurrence, its zero parts
! left out.

  pure subroutine miller_real(ds, nd, grd, ri, l0r, l0i, l1r, l1i, lr, li)
    implicit none

! Parameters
    integer, value :: ds, nd
    logical, value :: grd
    real(dp), intent(in), dimension(strip) :: ri, l0r, l0i, l1r, l1i
    real(dp), intent(out) :: lr(strip, 0:max_legendre), li(strip, 0:max_legendre)

! Local variables
    real(dp), dimension(strip) :: fa, fb, wr, wi, tr, ti, qr, qi
    integer :: d
    logical :: sel(strip)

    ! Two steps per turn from fa = u(d+1), fb = u(d), (ds - d) even: fa = u(d-1) with the
    ! sign of a real l(d), then fb = u(d-2) with that of an imaginary l(d-1).
    fa = 0
    fb = 1
    d = ds
    do while (d.ge.1)
      fa = fa - (2*d + 1)*(ri*fb)
      if (d - 1.le.nd) lr(:, d - 1) = fa
      if (grd .and. mod(ds - d, 3).eq.2) then
        sel = abs(fb).gt.big
        if (any(sel)) call miller_scale(sel, d - 1, nd, fa, fb, lr)
      end if
      if (d.eq.1) exit
      fb = fb + (2*d - 1)*(ri*fa)
      if (d - 2.le.nd) lr(:, d - 2) = fb
      if (grd .and. mod(ds - d + 1, 3).eq.2) then
        sel = abs(fa).gt.big
        if (any(sel)) call miller_scale(sel, d - 2, nd, fa, fb, lr)
      end if
      d = d - 2
    end do
    sel = l0r**2 + l0i**2.ge.l1r**2 + l1i**2
    wr = merge(l0r, l1r, sel)
    wi = merge(l0i, l1i, sel)
    if (mod(ds, 2).eq.0) then
      tr = merge(lr(:, 0), 0.0_dp, sel)
      ti = merge(0.0_dp, lr(:, 1), sel)
    else
      tr = merge(0.0_dp, lr(:, 1), sel)
      ti = merge(lr(:, 0), 0.0_dp, sel)
    end if
    qr = 1/max(tr*tr + ti*ti, tiny(1.0_dp))
    qi = (wi*tr - wr*ti)*qr
    qr = (wr*tr + wi*ti)*qr
    do d = 0, nd
      tr = lr(:, d)
      if (mod(ds - d, 2).eq.0) then
        lr(:, d) = qr*tr
        li(:, d) = qi*tr
      else
        lr(:, d) = -(qi*tr)
        li(:, d) = qr*tr
      end if
    end do

! Finished
    return
  end subroutine miller_real


!=========================================================================================
! Rescaling of miller_real: the lanes sel of fa, fb and of the stored moments lr(:, d0:nd)
! times 1/big.

  pure subroutine miller_scale(sel, d0, nd, fa, fb, lr)
    implicit none

! Parameters
    logical, intent(in) :: sel(strip)
    integer, value :: d0, nd
    real(dp), intent(inout), dimension(strip) :: fa, fb
    real(dp), intent(inout) :: lr(strip, 0:max_legendre)

! Local variables
    real(dp) :: tr(strip)
    integer :: kk

    tr = merge(1/big, 1.0_dp, sel)
    fa = fa*tr
    fb = fb*tr
    do kk = d0, nd
      lr(:, kk) = lr(:, kk)*tr
    end do

! Finished
    return
  end subroutine miller_scale


!=========================================================================================
! Appends the roots of a x^2 + b x + cc (a = 0: linear) inside (brk_eps, 1 - brk_eps) to
! the nb breakpoints brk.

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
! Rule s, ws on [0, ln] of base order n (nmid on a middle level) with the oscillation
! points of the phase |k| dzn per unit v; when on, sinh-mapped in the pieces between the
! nb breakpoints brk (fractions of ln), each about the feature nearest to it: cen with
! width h, cen2 with h2 and the breakpoints with hb (a feature's reach is its width plus
! its distance from the piece; the later candidates win ties).  A piece whose nearest
! feature sits at one end and that has a feature reaching it from the other end is halved,
! each half about its own end (a near ridge that enters at one end and leaves at the
! other).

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
    ! The candidates, the breakpoints first so that they win ties.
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
      ! The best feature at an end (within its width of it): the best one at the other
      ! end, if it reaches the piece within a tenth of its length, takes the other half.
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
! Nodal shapes v(j, q) of order p at the local barycentric points bl(:, q); lab(:, j)
! holds the exponents of node j at the local vertices.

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
! The part of v_shapes fixed by b0: a0(i, c) = (p b0(c) - (i - 1))/i and the products
! p0(i, c) = a0(1, c) .. a0(i, c), p0(0, c) = 1.

  pure subroutine v_base(p, b0, a0, p0)
    implicit none

! Parameters
    integer, value :: p
    real(dp), intent(in) :: b0(3)
    real(dp), intent(out) :: a0(3, 3), p0(0:3, 3)

! Local variables
    integer :: c, i

    do c = 1, 3
      p0(0, c) = 1
      do i = 1, p
        a0(i, c) = (p*b0(c) - (i - 1))*one_over(i)
        p0(i, c) = a0(i, c)*p0(i - 1, c)
      end do
    end do

! Finished
    return
  end subroutine v_base


!=========================================================================================
! cf(e, j) = coefficient of v^e in the shape N_j of order p at the local barycentrics
! b0 + v b1, b0 given by a0, p0 of v_base; lab(:, j) holds the exponents of node j at the
! local vertices.  The product over the vertices skips the factors R_0 = 1.

  pure subroutine v_shapes(p, m, lab, a0, p0, b1, cf)
    implicit none

! Parameters
    integer, value :: p, m
    integer, intent(in) :: lab(3, pm_max_shapes)
    real(dp), intent(in) :: a0(3, 3), p0(0:3, 3), b1(3)
    real(dp), intent(out) :: cf(0:3, pm_max_shapes)

! Local variables
    real(dp) :: pc(0:3, 0:3, 3), t(0:3), a1
    integer :: c, i, e, j, e1, e2, l, nt

    ! pc(e, i, c) = coefficient of v^e in R_i(b0(c) + v b1(c)).
    do c = 1, 3
      pc(0, 0:p, c) = p0(0:p, c)
      do i = 1, p
        a1 = p*b1(c)*one_over(i)
        do e = 1, i - 1
          pc(e, i, c) = a0(i, c)*pc(e, i - 1, c) + a1*pc(e - 1, i - 1, c)
        end do
        pc(i, i, c) = a1*pc(i - 1, i - 1, c)
      end do
    end do
    do j = 1, m
      nt = -1
      do c = 1, 3
        l = lab(c, j)
        if (l.eq.0) cycle
        if (nt.lt.0) then
          do e = 0, l
            cf(e, j) = pc(e, l, c)
          end do
        else
          t(0:nt) = cf(0:nt, j)
          cf(0:nt + l, j) = 0
          do e1 = 0, nt
            do e2 = 0, l
              cf(e1 + e2, j) = cf(e1 + e2, j) + t(e1)*pc(e2, l, c)
            end do
          end do
        end if
        nt = max(nt, 0) + l
      end do
    end do

! Finished
    return
  end subroutine v_shapes


!=========================================================================================
! Closest point to 0 of p0 + s a + v b over the unit square (tri false) or the triangle
! s, v >= 0, s + v <= 1, at distance d; e = 0 interior, else the active edge (1: s = 0,
! 2: v = 0, 3: s = 1 or s + v = 1, 4: v = 1).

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
    ! The interior only when the directions are clear of parallel (else its solution is
    ! noise and the least distance lies on an edge anyway).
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
    ! The edges along b (s = 0, 1) first, so that the edges along a win ties: a ridge
    ! along s has its feature where it crosses an edge along a.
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
! Distance d from 0 to the prism z0 + s z1 + a u + b w (s in [0, 1], a, b >= 0, a + b <= 1)
! and the parameter s of its closest point: the least distance to its five faces, the
! sides winning ties with the ends (a ridge along s ends where the sides say).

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
