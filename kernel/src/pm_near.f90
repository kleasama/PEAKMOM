! Near pairs (no shared vertex, distance < far_ratio diam): A, C over T = pt and B over
! an edge of T, against potentials of T' = ps (handbook sec:near).
!   Potential at x: e^(ikR)/R expanded in even powers of ikR (S to the sixth, S' to the
!     eighth; eq:exta, eq:extc); those terms in closed form (pm_static), the smooth
!     remainder by a rule on T'.
!   Outer rule on T: collapsed from the vertex farthest from T', sinh panels about the
!     closest approaches to T', its edges and its vertices.  Split pair (split_order):
!     closed forms only; the remainder has its own smooth rule on T, of the degree of
!     the rule on T'.
!   Thin T' (closed forms cancel, shape_cond): collapsed from its sharpest vertex, exact
!     ray moments along, panelled rule across.

module pm_near
! Constants
  use pm_kinds, only: dp, pi4
! Interfaces
  use pm_shapes, only: pm_shape_eval, pm_shape_nodes, pm_max_shapes
  use pm_quadrature, only: pm_tri_rule, pm_sinh_rule, pm_sinh_max, pm_sinh_interval, &
       pm_tri_max_degree, pm_tri_max_points, pm_gauss_1d, pm_max_extra
  use pm_static, only: pm_static_eval, pm_static_lanes
  use pm_geom, only: cross3, dist2, tri_normal, pt_tri, pt_seg_at, seg_seg_at, &
       seg_tri_at
  use pm_fmath, only: pm_eik, pm_flog

  implicit none

! Private by default.
  private

! Public entities.
  public :: pm_near_tri
  public :: pm_near_edge
! Outer-rule parts, also for curved pairs (pm_curved).
  public :: pm_near_level
  public :: pm_near_center
  public :: pm_near_line
  public :: pm_near_order_max

! Constant definitions
  integer, parameter :: ms = pm_max_shapes
! Centres per level, max order, points per remainder strip, centre activation width,
! minimum width.
  integer, parameter :: max_centers = 12
  integer, parameter :: pm_near_order_max = 32
  integer, parameter :: rstrip = 32
  real(dp), parameter :: active_ratio = 0.5_dp
  real(dp), parameter :: min_width = 1.0e-15_dp
! Ray through a point at collapsed coordinate u: only if u > ray_u (v is not defined at
! the apex); the width in v grows as 1/u, at most to 1/wide_u.
  real(dp), parameter :: ray_u = 1.0e-6_dp
  real(dp), parameter :: wide_u = 0.1_dp
! Static-series cancellation cancel_eps; thin T' above thin_tol/10 (shape_cond).
  real(dp), parameter :: cancel_eps = 1.0e-15_dp
  real(dp), parameter :: thin_tol = 1.0e-8_dp
! Ray dl >= ray_far of its length from x: Gauss-Legendre, ceiling(mmax/2 + ray_exp/
! asinh(2 dl)) points, max ray_gauss (no branch point in ellipse: foci 0, 1, semi-minor
! dl).
  real(dp), parameter :: ray_far = 0.5_dp
  real(dp), parameter :: ray_exp = 20.0_dp
  integer, parameter :: ray_gauss = 25
! T' shape growth above which T' is thin (shape_cond); measured: below it collapsed route
! gains < 2 decades.
  real(dp), parameter :: thin_gamma = 100.0_dp
! Remainder degree >= drop_deg (|k| diam > 8): u/2, u^2/24, u^3/720 (and the S'
! terms) extracted only at distance to T' <= drop_r(1:3) of the larger diam: rounding of
! the R^5 moment times k^6.
  integer, parameter :: drop_deg = 32
  real(dp), parameter :: drop_r(3) = [0.6_dp, 0.3_dp, 0.15_dp]
! Most points of the remainder rule (degree 34 on 4 sub-triangles).
  integer, parameter :: max_rem = 864
! Split pair: base order >= split_order (below it the errors of closed forms and remainder
! cancel), p <= split_p (p = 3 not frozen), remainder degree < drop_deg (above it the
! terms at large R lose digits).
  integer, parameter :: split_order = 10, split_p = 2
! Remainder of a split pair: |k| R >= rem_floor (points of the two rules can coincide at a
! small gap: rounding times 1/R^3).
  real(dp), parameter :: rem_floor = 1.0e-4_dp

! Type definitions
  type pair_ctx
    ! T, T', unit normals, 2 area of T, |k|; remainder rule on T': nrem points yr,
    ! nr(i, j) = w_i N_j(yr(:, i)) |T'|/(4 pi); base order n, max nj oscillation points
    ! per panel; thin: T' collapsed from vertex ia_s (exponents abc, 2 area a2s).
    real(dp) :: pt(3, 3), ps(3, 3), nt(3), ns(3), a2, ak, a2s
    real(dp) :: yr(3, max_rem), nr(max_rem, ms)
    complex(dp) :: k
    integer :: p, m, nrem, deg, n, nj, ia_s, abc(3, ms)
    logical :: want_c, thin, split
    real(dp) :: dm
  end type pair_ctx

  type pm_near_level
    ! Active sinh centres cen, widths wid on [0, 1].
    integer :: nc = 0
    real(dp) :: cen(max_centers), wid(max_centers)
  end type pm_near_level

contains

!=========================================================================================
! A_ij = int_T N_i int_T' g N_j in a; with want_c C_ij = int_T N_i int_T' dg/dn' N_j in
! c; i, j <= m = (p + 1)(p + 2)/2; collapsed rule, base order n, remainder degree rdeg.

  pure subroutine pm_near_tri(pt, ps, p, k, n, rdeg, want_c, a, c)
    implicit none

! Parameters
    real(dp), intent(in) :: pt(3, 3), ps(3, 3)
    integer, value :: p
    complex(dp), value :: k
    integer, value :: n, rdeg
    logical, value :: want_c
    complex(dp), intent(out) :: a(:, :), c(:, :)

! Local variables
    type(pair_ctx) :: cx
    type(pm_near_level) :: lv, lu
    real(dp) :: sv(pm_sinh_max), wv(pm_sinh_max), su(pm_sinh_max), wu(pm_sinh_max)
    real(dp) :: a0(3), eb(3), ec(3), e(3), bary(3), dv(3)
    real(dp) :: xq(pm_sinh_max, 3), nq(ms, pm_sinh_max), f(pm_sinh_max, 3)
    real(dp) :: bq(3, pm_tri_max_points), wq(pm_tri_max_points), acc(ms, ms, 4)
    real(dp) :: u, v, el, en
    integer :: ia, ib, ic, l, iv, ip, nvp, nup, st, iv1, iu1, m

    call setup(pt, ps, p, k, n, rdeg, want_c, cx)
    m = cx%m
    acc(1:m, 1:m, :) = 0

    ! Apex a0: vertex of T farthest from T'; rays to edge (b, c).
    do l = 1, 3
      dv(l) = pt_tri(pt(:, l), ps)
    end do
    ia = maxloc(dv, 1)
    ib = mod(ia, 3) + 1
    ic = mod(ib, 3) + 1
    a0 = pt(:, ia)
    eb = pt(:, ib) - a0
    ec = pt(:, ic) - a0
    el = norm2(ec - eb)

    ! Collapsed rule: rays v, points u on each ray.
    call v_centers(cx, ia, dv, lv)
    ! Each rule in chunks of whole sub-intervals that fit (iv1, iu1: next).
    iv1 = 1
    do while (iv1.gt.0)
      call pm_near_line(cx%n, cx%nj, lv, cx%ak*el, sv, wv, nvp, iv1)
      do iv = 1, nvp
        v = sv(iv)
        e = (1 - v)*eb + v*ec
        en = norm2(e)
        call segment_centers(a0, e, ps, lu)
        iu1 = 1
        do while (iu1.gt.0)
          call pm_near_line(cx%n, cx%nj, lu, cx%ak*en, su, wu, nup, iu1)
          do ip = 1, nup
            u = su(ip)
            xq(ip, :) = a0 + u*e
            bary(ia) = 1 - u
            bary(ib) = u*(1 - v)
            bary(ic) = u*v
            call pm_shape_eval(cx%p, bary, nq(:, ip), st)
            nq(1:m, ip) = (cx%a2*u*wu(ip)*wv(iv))*nq(1:m, ip)
          end do
          call extracted(cx, nup, xq, f)
          call static_part(cx, nup, xq, nq, f, acc)
          if (.not.cx%split) call remainder(cx, nup, xq, nq, f, acc)
        end do
      end do
    end do
    if (cx%split) then
      call pm_tri_rule(cx%deg, l, nup, bq, wq, st)
      do ip = 1, nup
        xq(ip, :) = matmul(pt, bq(:, ip))
        call pm_shape_eval(cx%p, bq(:, ip), nq(:, ip), st)
        nq(1:m, ip) = (0.5_dp*cx%a2*wq(ip))*nq(1:m, ip)
      end do
      call extracted(cx, nup, xq, f)
      call remainder(cx, nup, xq, nq, f, acc)
    end if
    a(1:m, 1:m) = cmplx(acc(1:m, 1:m, 1), acc(1:m, 1:m, 2), dp)
    if (want_c) c(1:m, 1:m) = cmplx(acc(1:m, 1:m, 3), acc(1:m, 1:m, 4), dp)

! Finished
    return
  end subroutine pm_near_tri


!=========================================================================================
! B_ij = int_(edge l of T) N_i int_T' g N_j in b (arc length; edge l from pt(:, l + 1) to
! pt(:, l + 2), cyclic), i, j <= (p + 1)(p + 2)/2; panelled rule, base order n,
! remainder degree rdeg.

  pure subroutine pm_near_edge(pt, l, ps, p, k, n, rdeg, b)
    implicit none

! Parameters
    real(dp), intent(in) :: pt(3, 3)
    integer, value :: l
    real(dp), intent(in) :: ps(3, 3)
    integer, value :: p
    complex(dp), value :: k
    integer, value :: n, rdeg
    complex(dp), intent(out) :: b(:, :)

! Local variables
    type(pair_ctx) :: cx
    type(pm_near_level) :: lv
    real(dp) :: su(pm_sinh_max), wu(pm_sinh_max), e0(3), e(3), bary(3)
    real(dp) :: xq(pm_sinh_max, 3), nq(ms, pm_sinh_max), f(pm_sinh_max, 3)
    real(dp) :: acc(ms, ms, 4)
    real(dp) :: u, el
    integer :: ia, ib, ip, nup, st, iu1, m

    call setup(pt, ps, p, k, n, rdeg, .false., cx)
    m = cx%m
    acc(1:m, 1:m, 1:2) = 0
    ia = 1 + mod(l, 3)
    ib = 1 + mod(ia, 3)
    e0 = pt(:, ia)
    e = pt(:, ib) - e0
    el = norm2(e)
    call segment_centers(e0, e, ps, lv)
    iu1 = 1
    do while (iu1.gt.0)
      call pm_near_line(cx%n, cx%nj, lv, cx%ak*el, su, wu, nup, iu1)
      do ip = 1, nup
        u = su(ip)
        xq(ip, :) = e0 + u*e
        bary = 0
        bary(ia) = 1 - u
        bary(ib) = u
        call pm_shape_eval(cx%p, bary, nq(:, ip), st)
        nq(1:m, ip) = (el*wu(ip))*nq(1:m, ip)
      end do
      call extracted(cx, nup, xq, f)
      call static_part(cx, nup, xq, nq, f, acc)
      if (.not.cx%split) call remainder(cx, nup, xq, nq, f, acc)
    end do
    if (cx%split) then
      nup = 3*cx%deg/4 + 1
      call pm_gauss_1d(nup, su, wu, st)
      do ip = 1, nup
        xq(ip, :) = e0 + su(ip)*e
        bary = 0
        bary(ia) = 1 - su(ip)
        bary(ib) = su(ip)
        call pm_shape_eval(cx%p, bary, nq(:, ip), st)
        nq(1:m, ip) = (el*wu(ip))*nq(1:m, ip)
      end do
      call extracted(cx, nup, xq, f)
      call remainder(cx, nup, xq, nq, f, acc)
    end if
    b(1:m, 1:m) = cmplx(acc(1:m, 1:m, 1), acc(1:m, 1:m, 2), dp)

! Finished
    return
  end subroutine pm_near_edge


!=========================================================================================
! Sinh centres lv of the v level (tab:centres): rays from the apex a (vertex ia) of T to
! the edge (b, c) that pass close to T'.  dv: distances of the vertices of T to T'.
! Widths are in v.

  pure subroutine v_centers(cx, ia, dv, lv)
    implicit none

! Parameters
    type(pair_ctx), intent(in) :: cx
    integer, value :: ia
    real(dp), intent(in) :: dv(3)
    type(pm_near_level), intent(out) :: lv

! Local variables
    real(dp), dimension(3) :: a, b, c, eb, ec, s1, s2, xc
    real(dp) :: u, v, d, el, t
    integer :: ib, ic, l

    ib = mod(ia, 3) + 1
    ic = mod(ib, 3) + 1
    a = cx%pt(:, ia)
    b = cx%pt(:, ib)
    c = cx%pt(:, ic)
    eb = b - a
    ec = c - a
    el = norm2(ec - eb)
    call pm_near_center(lv, 0.0_dp, dv(ib)/el)
    call pm_near_center(lv, 1.0_dp, dv(ic)/el)
    do l = 1, 3
      s1 = cx%ps(:, l)
      s2 = cx%ps(:, mod(l, 3) + 1)
      ! Rays through the points of edge (s1, s2) of T' closest to T and to a.
      call seg_tri_at(s1, s2, cx%pt, xc, d)
      call pm_near_collapsed(xc - a, eb, ec, cx%nt, u, v)
      if (u.gt.ray_u) call pm_near_center(lv, v, d/(max(u, wide_u)*el))
      call pt_seg_at(a, s1, s2, xc, d)
      call pm_near_collapsed(xc - a, eb, ec, cx%nt, u, v)
      if (u.gt.ray_u) call pm_near_center(lv, v, d/(max(u, wide_u)*el))
      ! Points of edge (b, c) closest to edge (s1, s2) and to its vertex s1.
      call seg_seg_at(b, c, s1, s2, v, t, d)
      call pm_near_center(lv, v, d/el)
      call pt_seg_at(s1, b, c, xc, d)
      call pm_near_center(lv, dot_product(xc - b, ec - eb)/(el*el), d/el)
      ! Projection of s1, if inside T.
      d = dot_product(s1 - a, cx%nt)
      call pm_near_collapsed(s1 - d*cx%nt - a, eb, ec, cx%nt, u, v)
      if (u.gt.ray_u .and. u.lt.1 .and. v.gt.0 .and. v.lt.1) then
        call pm_near_center(lv, v, abs(d)/(max(u, wide_u)*el))
      end if
    end do

! Finished
    return
  end subroutine v_centers


!=========================================================================================
! Sinh centres lv of the segment a + u e, 0 <= u <= 1 (tab:centres): its closest
! approach to T' = ps, to the edges and to the vertices of T'.  Widths are in u.

  pure subroutine segment_centers(a, e, ps, lv)
    implicit none

! Parameters
    real(dp), intent(in) :: a(3), e(3), ps(3, 3)
    type(pm_near_level), intent(out) :: lv

! Local variables
    real(dp) :: xc(3), u, t, d, en
    integer :: l

    en = norm2(e)
    call seg_tri_at(a, a + e, ps, xc, d)
    call pm_near_center(lv, min(max(dot_product(xc - a, e)/(en*en), 0.0_dp), 1.0_dp), &
         d/en)
    do l = 1, 3
      call seg_seg_at(a, a + e, ps(:, l), ps(:, mod(l, 3) + 1), u, t, d)
      call pm_near_center(lv, u, d/en)
    end do
    do l = 1, 3
      call pt_seg_at(ps(:, l), a, a + e, xc, d)
      call pm_near_center(lv, dot_product(xc - a, e)/(en*en), d/en)
    end do

! Finished
    return
  end subroutine segment_centers


!=========================================================================================
! T' shape cancellation in closed forms: cancel_eps c, c = (diam' diam/2|T'|)^(p + 1)
! (diam: larger of pair, diam': T'); with static series cf = cancel_eps c
! sum_(q <= 3) (|k| dmax)^(2q)/(2q)!.  Thin if cancel_eps c > thin_tol/10, or cf >
! thin_tol/10 with c > thin_gamma.

  pure subroutine shape_cond(pt, ps, p, k, thin)
    implicit none

! Parameters
    real(dp), intent(in) :: pt(3, 3), ps(3, 3)
    integer, value :: p
    complex(dp), value :: k
    logical, intent(out) :: thin

! Local variables
    real(dp) :: dm, ds, c, x2, cf
    integer :: i, j

    ds = maxval(norm2(ps - ps(:, [2, 3, 1]), dim=1))
    dm = max(maxval(norm2(pt - pt(:, [2, 3, 1]), dim=1)), ds)
    c = (ds*dm/norm2(cross3(ps(:, 2) - ps(:, 1), ps(:, 3) - ps(:, 1))))**(p + 1)
    x2 = 0
    do i = 1, 3
      do j = 1, 3
        x2 = max(x2, dist2(pt(:, i), ps(:, j)))
      end do
    end do
    x2 = x2*abs(k)**2
    cf = cancel_eps*c*(1 + x2*(0.5_dp + x2*(1.0_dp/24 + x2/720)))
    thin = cancel_eps*c.gt.0.1_dp*thin_tol .or. (cf.gt.0.1_dp*thin_tol .and. &
         c.gt.thin_gamma)

! Finished
    return
  end subroutine shape_cond


!=========================================================================================
! Pair context: geometry, orders (n, oscillation points for pair diameter), remainder
! rule on T' of degree rdeg.

  pure subroutine setup(pt, ps, p, k, n, rdeg, want_c, cx)
    implicit none

! Parameters
    real(dp), intent(in) :: pt(3, 3), ps(3, 3)
    integer, value :: p
    complex(dp), value :: k
    integer, value :: n, rdeg
    logical, value :: want_c
    type(pair_ctx), intent(out) :: cx

! Local variables
    real(dp) :: dmax, ang(3), d1(3), d2(3)
    integer :: i, j, st

    cx%pt = pt
    cx%ps = ps
    cx%nt = tri_normal(pt)
    cx%ns = tri_normal(ps)
    cx%a2 = norm2(cross3(pt(:, 2) - pt(:, 1), pt(:, 3) - pt(:, 1)))
    cx%a2s = norm2(cross3(ps(:, 2) - ps(:, 1), ps(:, 3) - ps(:, 1)))
    ! Thin T' collapsed from sharpest vertex.
    call shape_cond(pt, ps, p, k, cx%thin)
    do i = 1, 3
      d1 = ps(:, mod(i, 3) + 1) - ps(:, i)
      d2 = ps(:, mod(i + 1, 3) + 1) - ps(:, i)
      ang(i) = dot_product(d1, d2)/(norm2(d1)*norm2(d2))
    end do
    cx%ia_s = maxloc(ang, 1)
    call pm_shape_nodes(p, cx%abc, st)
    cx%k = k
    cx%ak = abs(k)
    cx%p = p
    cx%m = (p + 1)*(p + 2)/2
    cx%want_c = want_c
    cx%n = min(max(n, 1), pm_near_order_max)
    dmax = 0
    do i = 1, 3
      do j = 1, 3
        dmax = max(dmax, norm2(pt(:, i) - ps(:, j)))
      end do
    end do
    cx%nj = min(pm_max_extra, ceiling(0.5_dp*cx%ak*dmax))
    cx%deg = rdeg
    cx%split = cx%n.ge.split_order .and. p.le.split_p .and. rdeg.lt.drop_deg
    cx%dm = sqrt(max(dist2(pt(:, 1), pt(:, 2)), dist2(pt(:, 2), pt(:, 3)), &
         dist2(pt(:, 3), pt(:, 1)), dist2(ps(:, 1), ps(:, 2)), &
         dist2(ps(:, 2), ps(:, 3)), dist2(ps(:, 3), ps(:, 1))))
    call remainder_rule(cx)

! Finished
    return
  end subroutine setup


!=========================================================================================
! Collapsed (u, v) of r = u ((1 - v) eb + v ec) in triangle (0, eb, ec), unit normal nt.

  pure subroutine pm_near_collapsed(r, eb, ec, nt, u, v)
    implicit none

! Parameters
    real(dp), intent(in) :: r(3), eb(3), ec(3), nt(3)
    real(dp), intent(out) :: u, v

! Local variables
    real(dp) :: a2, lb, lc

    a2 = dot_product(cross3(eb, ec), nt)
    lb = dot_product(cross3(r, ec), nt)/a2
    lc = dot_product(cross3(eb, r), nt)/a2
    u = lb + lc
    v = 0
    if (u.gt.tiny(1.0_dp)) v = lc/u

! Finished
    return
  end subroutine pm_near_collapsed


!=========================================================================================
! Adds sinh centre cen, width wid, to lv if active and not within that width of a
! narrower centre; takes out each wider centre that has cen within its own width.

  pure subroutine pm_near_center(lv, cen, wid)
    implicit none

! Parameters
    type(pm_near_level), intent(inout) :: lv
    real(dp), value :: cen, wid

! Local variables
    integer :: i, n

    if (.not.(wid.lt.active_ratio)) return
    do i = 1, lv%nc
      if (abs(cen - lv%cen(i)).le.wid .and. lv%wid(i).le.wid) return
    end do
    n = 0
    do i = 1, lv%nc
      if (abs(cen - lv%cen(i)).le.lv%wid(i)) cycle
      n = n + 1
      lv%cen(n) = lv%cen(i)
      lv%wid(n) = lv%wid(i)
    end do
    lv%nc = n
    if (n.ge.max_centers) return
    lv%nc = n + 1
    lv%cen(n + 1) = cen
    lv%wid(n + 1) = wid

! Finished
    return
  end subroutine pm_near_center


!=========================================================================================
! Rule s, ws on [0, 1] for level lv: sub-intervals bounded by centre midpoints
! (centres may lie outside [0, 1]), each sinh-mapped about nearest centre (plain
! Gauss-Legendre if none), base order n, at most nj oscillation points per panel for
! phase ak.  Sub-intervals from i1 that fit s; i1 then next (0 after last).

  pure subroutine pm_near_line(n, nj, lv, ak, s, ws, nk, i1)
    implicit none

! Parameters
    integer, value :: n, nj
    type(pm_near_level), intent(in) :: lv
    real(dp), value :: ak
    real(dp), intent(out) :: s(:), ws(:)
    integer, intent(out) :: nk
    integer, intent(inout) :: i1

! Local variables
    real(dp) :: cen(max_centers), wid(max_centers), bd(max_centers + 1), c, h, t, best, d
    integer :: nb, i, j, np, jn

    ! Sort centres; bounds 0, 1, midpoints, sorted.
    cen(1:lv%nc) = lv%cen(1:lv%nc)
    wid(1:lv%nc) = lv%wid(1:lv%nc)
    do i = 2, lv%nc
      c = cen(i)
      h = wid(i)
      j = i - 1
      do while (j.ge.1)
        if (cen(j).le.c) exit
        cen(j + 1) = cen(j)
        wid(j + 1) = wid(j)
        j = j - 1
      end do
      cen(j + 1) = c
      wid(j + 1) = h
    end do
    bd(1) = 0
    bd(2) = 1
    nb = 2
    do i = 1, lv%nc - 1
      t = 0.5_dp*(cen(i) + cen(i + 1))
      if (t.gt.0 .and. t.lt.1) then
        nb = nb + 1
        bd(nb) = t
      end if
    end do
    do i = 2, nb
      t = bd(i)
      j = i - 1
      do while (j.ge.1)
        if (bd(j).le.t) exit
        bd(j + 1) = bd(j)
        j = j - 1
      end do
      bd(j + 1) = t
    end do
    nk = 0
    do i = i1, nb - 1
      if (bd(i + 1) - bd(i).le.1.0e-12_dp) cycle
      ! Nearest centre to sub-interval.
      jn = 0
      best = huge(1.0_dp)
      do j = 1, lv%nc
        d = max(bd(i) - cen(j), cen(j) - bd(i + 1), 0.0_dp)
        if (d.lt.best) then
          best = d
          jn = j
        end if
      end do
      c = 0
      h = 1
      if (jn.gt.0) then
        c = cen(jn)
        h = max(wid(jn), min_width)
      end if
      call pm_sinh_rule(n, nj, ak, bd(i), bd(i + 1), c, h, jn.gt.0, s(nk + 1:), &
           ws(nk + 1:), np)
      if (nk + np.gt.size(s)) then
        i1 = i
        return
      end if
      nk = nk + np
    end do
    i1 = 0

! Finished
    return
  end subroutine pm_near_line


!=========================================================================================
! f(i, 1:3) = 1 if the terms of R, R^3, R^5 are extracted at x(i, :), else 0 (drop_deg).

  pure subroutine extracted(cx, npt, x, f)
    implicit none

! Parameters
    type(pair_ctx), intent(in) :: cx
    integer, value :: npt
    real(dp), intent(in) :: x(:, :)
    real(dp), intent(out) :: f(:, :)

! Local variables
    integer :: i

    f(1:npt, :) = 1
    if (cx%deg.lt.drop_deg) return
    do i = 1, npt
      f(i, :) = merge(1.0_dp, 0.0_dp, pt_tri(x(i, :), cx%ps).le.drop_r*cx%dm)
    end do

! Finished
    return
  end subroutine extracted


!=========================================================================================
! Closed-form part of the moments over points x(1:npt, :) of T, nq(i, a) = w_a N_i(x_a):
! acc(i, j, 1:2) += sum_a nq(i, a) S_j(x_a), acc(i, j, 3:4) += sum_a nq(i, a) S'_j(x_a)
! (want_c; real, imaginary part), S_j = int_T' g N_j, S'_j = int_T' dg/dn' N_j: terms
! 1/R .. R^5 and w/R^3 .. w R^5 (w = (x - y).n') of the even powers of ikR (eq:sj,
! eq:spj); f: extracted.

  pure subroutine static_part(cx, npt, x, nq, f, acc)
    implicit none

! Parameters
    type(pair_ctx), intent(in) :: cx
    integer, value :: npt
    real(dp), intent(in), contiguous :: x(:, :), nq(:, :), f(:, :)
    real(dp), intent(inout) :: acc(ms, ms, 4)

! Local variables
    integer, parameter :: nx = pm_static_lanes, nh = nx/2
    real(dp) :: s0(nx, ms), sr(nx, 3, ms), sd(nx, ms), s0t(ms), srt(3, ms), sdt(ms)
    real(dp) :: xl(nx, 3), w(nx), wn(nx, ms), s(nx, 4), t(nh), e(nx, 3)
    complex(dp) :: kk2, ca(3), cc(4)
    integer :: m, nacc, i0, np, i, j, ip, q

    m = cx%m
    nacc = merge(4, 2, cx%want_c)
    ! Series coefficients of R, R^3, R^5 and of w/R, w R, w R^3, w R^5.
    kk2 = cx%k*cx%k
    ca = [-kk2/2, kk2**2/24, -kk2**3/720]/pi4
    cc = [kk2/2, -kk2**2/8, kk2**3/144, -kk2**4/5760]/pi4
    do i0 = 1, npt, nx
      ! Lanes above np: last point, weight 0.
      np = min(nx, npt - i0 + 1)
      wn(:, 1:m) = 0
      do ip = 1, nx
        xl(ip, :) = x(i0 + min(ip, np) - 1, :)
        e(ip, :) = f(i0 + min(ip, np) - 1, :)
      end do
      do ip = 1, np
        wn(ip, 1:m) = nq(1:m, i0 + ip - 1)
      end do
      if (cx%thin) then
        s0 = 0
        sr = 0
        sd = 0
        do ip = 1, np
          call thin_static(cx, xl(ip, :), s0t, srt, sdt)
          s0(ip, 1:m) = s0t(1:m)
          sr(ip, 1:3, 1:m) = srt(1:3, 1:m)
          sd(ip, 1:m) = sdt(1:m)
        end do
      else
        call pm_static_eval(xl, cx%ps, cx%p, cx%abc, s0, sr, sd)
      end if
      w = (xl(:, 1) - cx%ps(1, 1))*cx%ns(1) + (xl(:, 2) - cx%ps(2, 1))*cx%ns(2) &
           + (xl(:, 3) - cx%ps(3, 1))*cx%ns(3)
      do j = 1, m
        do q = 1, 3
          sr(:, q, j) = e(:, q)*sr(:, q, j)
        end do
        s(:, 1) = s0(:, j)/pi4 + real(ca(1), dp)*sr(:, 1, j) &
             + real(ca(2), dp)*sr(:, 2, j) + real(ca(3), dp)*sr(:, 3, j)
        s(:, 2) = aimag(ca(1))*sr(:, 1, j) + aimag(ca(2))*sr(:, 2, j) &
             + aimag(ca(3))*sr(:, 3, j)
        if (cx%want_c) then
          s(:, 3) = sd(:, j)/pi4 + w*(real(cc(1), dp)*s0(:, j) &
               + real(cc(2), dp)*sr(:, 1, j) + real(cc(3), dp)*sr(:, 2, j) &
               + real(cc(4), dp)*sr(:, 3, j))
          s(:, 4) = w*(aimag(cc(1))*s0(:, j) + aimag(cc(2))*sr(:, 1, j) &
               + aimag(cc(3))*sr(:, 2, j) + aimag(cc(4))*sr(:, 3, j))
        end if
        ! Sum over lanes: halves first (SIMD), then across the half.
        do q = 1, nacc
          do i = 1, m
            t = wn(1:nh, i)*s(1:nh, q) + wn(nh + 1:, i)*s(nh + 1:, q)
            acc(i, j, q) = acc(i, j, q) + sum(t)
          end do
        end do
      end do
    end do

! Finished
    return
  end subroutine static_part


!=========================================================================================
! Smooth remainder of static_part (same arguments, same acc; split pair: points x of the
! smooth rule on T) by the rule on T' (yr, nr):
! kernels (e^z - 1 - f1 z^2/2 - f2 z^4/24 - f3 z^6/720)/(4 pi R) and, with want_c,
! w ((1 - z) e^z - 1 + z^2/2 + f1 z^4/8 + f2 z^6/144 + f3 z^8/5760)/(4 pi R^3), z = ikR.
! Strips of points of T; real and imaginary parts as pm_far.

  pure subroutine remainder(cx, npt, x, nq, f, acc)
    implicit none

! Parameters
    type(pair_ctx), intent(in) :: cx
    integer, value :: npt
    real(dp), intent(in) :: x(pm_sinh_max, 3), nq(ms, pm_sinh_max), f(pm_sinh_max, 3)
    real(dp), intent(inout) :: acc(ms, ms, 4)

! Local variables
    real(dp), dimension(rstrip) :: w, r, er, ei, ur, ui, ar, ai, br, bi, cr, ci, wr3
    real(dp) :: h(rstrip, ms, 4), e(rstrip, 3), k2, k2i, kr, ki, y(3)
    integer :: m, i0, ns, i, j, iy, q, nacc

    if (cx%ak.le.0) return
    m = cx%m
    nacc = merge(4, 2, cx%want_c)
    kr = real(cx%k, dp)
    ki = aimag(cx%k)
    k2 = real(cx%k*cx%k, dp)
    k2i = aimag(cx%k*cx%k)
    do i0 = 1, npt, rstrip
      ns = min(rstrip, npt - i0 + 1)
      do i = 1, ns
        w(i) = (x(i0 + i - 1, 1) - cx%ps(1, 1))*cx%ns(1) + (x(i0 + i - 1, 2) - &
             cx%ps(2, 1))*cx%ns(2) + (x(i0 + i - 1, 3) - cx%ps(3, 1))*cx%ns(3)
        e(i, :) = f(i0 + i - 1, :)
      end do
      h(1:ns, 1:m, 1:nacc) = 0
      do iy = 1, cx%nrem
        y = cx%yr(:, iy)
        do i = 1, ns
          r(i) = sqrt((x(i0 + i - 1, 1) - y(1))**2 + (x(i0 + i - 1, 2) - y(2))**2 &
               + (x(i0 + i - 1, 3) - y(3))**2)
        end do
        if (cx%split) r(1:ns) = max(r(1:ns), rem_floor/cx%ak)
        call pm_eik(cx%k, r, ns, er, ei)
        ! u = z^2 = -k^2 R^2; a = (e^z - 1 - u/2 - u^2/24 - u^3/720)/R.
        do i = 1, ns
          ur(i) = -k2*r(i)*r(i)
          ui(i) = -k2i*r(i)*r(i)
          br(i) = e(i, 2)/24 + e(i, 3)*ur(i)/720
          bi(i) = e(i, 3)*ui(i)/720
          cr(i) = e(i, 1)*0.5_dp + ur(i)*br(i) - ui(i)*bi(i)
          ci(i) = ur(i)*bi(i) + ui(i)*br(i)
          ar(i) = (er(i) - 1.0_dp - (ur(i)*cr(i) - ui(i)*ci(i)))/r(i)
          ai(i) = (ei(i) - (ur(i)*ci(i) + ui(i)*cr(i)))/r(i)
        end do
        do j = 1, m
          h(1:ns, j, 1) = h(1:ns, j, 1) + cx%nr(iy, j)*ar(1:ns)
          h(1:ns, j, 2) = h(1:ns, j, 2) + cx%nr(iy, j)*ai(1:ns)
        end do
        if (.not.cx%want_c) cycle
        ! c = w ((1 - z) e^z - 1 + u/2 + u^2/8 + u^3/144 + u^4/5760)/R^3.
        do i = 1, ns
          br(i) = e(i, 2)/144 + e(i, 3)*ur(i)/5760
          bi(i) = e(i, 3)*ui(i)/5760
          cr(i) = e(i, 1)*0.125_dp + ur(i)*br(i) - ui(i)*bi(i)
          ci(i) = ur(i)*bi(i) + ui(i)*br(i)
          br(i) = 0.5_dp + ur(i)*cr(i) - ui(i)*ci(i)
          bi(i) = ur(i)*ci(i) + ui(i)*cr(i)
          cr(i) = 1.0_dp + ki*r(i)                      ! 1 - z = 1 + ki R - i kr R
          ci(i) = -kr*r(i)
          wr3(i) = w(i)/(r(i)*r(i)*r(i))
          ar(i) = wr3(i)*(cr(i)*er(i) - ci(i)*ei(i) - 1.0_dp + ur(i)*br(i) - &
               ui(i)*bi(i))
          ai(i) = wr3(i)*(cr(i)*ei(i) + ci(i)*er(i) + ur(i)*bi(i) + ui(i)*br(i))
        end do
        do j = 1, m
          h(1:ns, j, 3) = h(1:ns, j, 3) + cx%nr(iy, j)*ar(1:ns)
          h(1:ns, j, 4) = h(1:ns, j, 4) + cx%nr(iy, j)*ai(1:ns)
        end do
      end do
      do q = 1, nacc
        do j = 1, m
          do i = 1, ns
            acc(1:m, j, q) = acc(1:m, j, q) + h(i, j, q)*nq(1:m, i0 + i - 1)
          end do
        end do
      end do
    end do

! Finished
    return
  end subroutine remainder


!=========================================================================================
! Static potentials of thin T' (as pm_static_eval): collapsed from c = ps(:, ia_s),
! y = c + u ((1 - v) e_b + v e_c), Jacobian 2|T'| u.  Exact ray moments int u^m R^q du
! (q = -3, -1, 1, 3, 5; ray_moments) against shapes as polynomials in u (ray_shapes);
! across, rule about far-edge closest point, rays through projection of x and sides.

  pure subroutine thin_static(cx, x, s0, sr, sd)
    implicit none

! Parameters
    type(pair_ctx), intent(in) :: cx
    real(dp), intent(in) :: x(3)
    real(dp), intent(out) :: s0(ms), sr(3, ms), sd(ms)

! Local variables
    type(pm_near_level) :: lv
    real(dp) :: sv(4*pm_sinh_interval), wv(4*pm_sinh_interval)
    real(dp) :: c(3), e(3), eb(3), ec(3), xc(3), xp(3)
    real(dp) :: d(3), pv(3), cf(0:3, ms), mo(0:10, 5), w, el, dd, ux, vx, rate, v, sc
    integer :: ia, ib, ic, iv, nv, j, a, q, iv1

    ia = cx%ia_s
    ib = mod(ia, 3) + 1
    ic = mod(ib, 3) + 1
    c = cx%ps(:, ia)
    eb = cx%ps(:, ib) - c
    ec = cx%ps(:, ic) - c
    e = ec - eb
    el = norm2(e)
    w = dot_product(x - c, cx%ns)
    ! Centres: far-edge closest point, sides, ray through projection.
    lv%nc = 0
    call pt_seg_at(x, cx%ps(:, ib), cx%ps(:, ic), xc, dd)
    call pm_near_center(lv, dot_product(xc - cx%ps(:, ib), e)/(el*el), dd/el)
    call pt_seg_at(x, c, cx%ps(:, ib), xc, dd)
    call pm_near_center(lv, 0.0_dp, dd/el)
    call pt_seg_at(x, c, cx%ps(:, ic), xc, dd)
    call pm_near_center(lv, 1.0_dp, dd/el)
    xp = x - w*cx%ns
    call pm_near_collapsed(xp - c, eb, ec, cx%ns, ux, vx)
    if (ux.gt.ray_u .and. vx.gt.0 .and. vx.lt.1) then
      pv = c + (1 - vx)*eb + vx*ec
      call pt_seg_at(x, c, pv, xc, dd)
      rate = norm2(cross3(e, pv - c))/norm2(pv - c)*min(ux, 1.0_dp)
      call pm_near_center(lv, vx, dd/max(rate, min_width))
    end if
    ! Four centres: max four sub-intervals, all in sv, wv.
    iv1 = 1
    call pm_near_line(cx%n, cx%nj, lv, cx%ak*el, sv, wv, nv, iv1)
    s0(1:cx%m) = 0
    sr(:, 1:cx%m) = 0
    sd(1:cx%m) = 0
    do iv = 1, nv
      v = sv(iv)
      d = (1 - v)*eb + v*ec
      call ray_moments(dot_product(d, d), -2*dot_product(d, x - c), &
           dot_product(x - c, x - c), sum(cross3(d, x - c)**2)/dot_product(d, d), &
           norm2(x - c), norm2(x - c - d), cx%p + 1, cx%want_c, mo)
      call ray_shapes(cx%p, cx%m, cx%abc, ia, ib, ic, v, cf)
      sc = cx%a2s*wv(iv)
      do j = 1, cx%m
        do a = 0, cx%p
          s0(j) = s0(j) + sc*cf(a, j)*mo(a + 1, 2)
          do q = 1, 3
            sr(q, j) = sr(q, j) + sc*cf(a, j)*mo(a + 1, 2 + q)
          end do
          if (cx%want_c) sd(j) = sd(j) + sc*w*cf(a, j)*mo(a + 1, 1)
        end do
      end do
    end do

! Finished
    return
  end subroutine thin_static


!=========================================================================================
! mo(m, iq) = int_0^1 u^m R^q du, R^2 = a u^2 + b u + cc = a (u - u*)^2 + rho2; end values
! r0, r1, min squared distance rho2 from vectors (sums cancel near line); q = -3 (iq = 1,
! want3), -1, 1, 3, 5, m <= mmax.  Recurrence (m + q + 2) a I(m+1) = [u^m R^(q+2)]_0^1 -
! (m + q/2 + 1) b I(m) - m cc I(m-1) from stable bases; loses distance/length per step,
! so rays >= ray_far of length from x use Gauss-Legendre.

  pure subroutine ray_moments(a, b, cc, rho2, r0, r1, mmax, want3, mo)
    implicit none

! Parameters
    real(dp), value :: a, b, cc, rho2, r0, r1
    integer, value :: mmax
    logical, value :: want3
    real(dp), intent(out) :: mo(0:10, 5)

! Local variables
    real(dp) :: sa, us, s0, s1, t, dl, xg(ray_gauss), wg(ray_gauss), r
    integer :: m, iq, q, mq, i, n, st

    sa = sqrt(a)
    us = -b/(2*a)
    mo = 0
    if (us.gt.0 .and. us.lt.1) then
      dl = sqrt(rho2/a)
    else
      dl = min(r0, r1)/sa
    end if
    if (dl.ge.ray_far) then
      n = min(ray_gauss, ceiling(0.5_dp*mmax + ray_exp/asinh(2*dl)))
      call pm_gauss_1d(n, xg, wg, st)
      do i = 1, n
        r = sqrt(max(a*xg(i)**2 + b*xg(i) + cc, 0.0_dp))
        do iq = merge(1, 2, want3), 5
          t = wg(i)*r**(2*iq - 5)
          do m = 0, mmax
            mo(m, iq) = mo(m, iq) + t*xg(i)**m
          end do
        end do
      end do
      return
    end if
    s0 = -us*sa
    s1 = (1 - us)*sa
    ! q = -1: log of end distances, non-cancelling form.
    if (us.gt.0 .and. us.lt.1) then
      mo(0, 2) = pm_flog((r1 + s1)*(r0 - s0)/max(rho2, tiny(rho2)))/sa
    else if (s0 + s1.ge.0) then
      mo(0, 2) = pm_flog((r1 + s1)/(r0 + s0))/sa
    else
      mo(0, 2) = pm_flog((r0 - s0)/(r1 - s1))/sa
    end if
    do iq = 2, 5
      q = 2*iq - 5
      mq = mmax + 2*(5 - iq)
      if (iq.gt.2) mo(0, iq) = a*mo(2, iq - 1) + b*mo(1, iq - 1) + cc*mo(0, iq - 1)
      do m = 0, mq - 1
        t = r1**(q + 2) - merge(r0**(q + 2), 0.0_dp, m.eq.0) - m*cc*mo(max(m - 1, 0), iq)
        mo(m + 1, iq) = (t - (m + 0.5_dp*q + 1)*b*mo(m, iq))/((m + q + 2)*a)
      end do
    end do
    if (.not.want3) return
    ! q = -3: cancellation-free base; m = 1 from m = 0 identity, m = 2 from R^2.
    if (us.gt.0 .and. us.lt.1) then
      mo(0, 1) = ((2*a + b)/r1 - b/r0)/(2*a*max(rho2, tiny(rho2)))
    else
      mo(0, 1) = 2*(a + b)/(r0*r1*((2*a + b)*r0 + b*r1))
    end if
    mo(1, 1) = (1/r0 - 1/r1 - 0.5_dp*b*mo(0, 1))/a
    mo(2, 1) = (mo(0, 2) - b*mo(1, 1) - cc*mo(0, 1))/a
    do m = 2, mmax - 1
      mo(m + 1, 1) = (1/r1 - (m - 0.5_dp)*b*mo(m, 1) - m*cc*mo(m - 1, 1))/((m - 1)*a)
    end do

! Finished
    return
  end subroutine ray_moments


!=========================================================================================
! Order-p shapes along ray v as polynomials cf(a, j) u^a: local barycentrics 1 - u,
! (1 - v) u, v u at ia, ib, ic, nodal products of pm_shapes (other rounding, do not
! merge).

  pure subroutine ray_shapes(p, m, abc, ia, ib, ic, v, cf)
    implicit none

! Parameters
    integer, value :: p, m, ia, ib, ic
    integer, intent(in) :: abc(3, ms)
    real(dp), value :: v
    real(dp), intent(out) :: cf(0:3, ms)

! Local variables
    real(dp) :: f0(3), f1(3), c(0:3), g0, g1
    integer :: j, l, k, a

    f0 = 0
    f1 = 0
    f0(ia) = 1
    f1(ia) = -1
    f1(ib) = 1 - v
    f1(ic) = v
    cf = 0
    do j = 1, m
      c = 0
      c(0) = 1
      do l = 1, 3
        do k = 0, abc(l, j) - 1
          g0 = (p*f0(l) - k)/(k + 1.0_dp)
          g1 = p*f1(l)/(k + 1.0_dp)
          do a = 3, 1, -1
            c(a) = g0*c(a) + g1*c(a - 1)
          end do
          c(0) = g0*c(0)
        end do
      end do
      cf(:, j) = c
    end do

! Finished
    return
  end subroutine ray_shapes


!=========================================================================================
! Remainder rule on T': points yr(:, i), weighted shapes nr(i, j) = w_i N_j(yr(:, i))
! |T'|/(4 pi). Degree cx%deg; above 40: 40 less, on 4 congruent sub-triangles.

  pure subroutine remainder_rule(cx)
    implicit none

! Parameters
    type(pair_ctx), intent(inout) :: cx

! Local variables
    real(dp) :: bq(3, max_rem), wq(max_rem), b(3, max_rem/4), sc
    real(dp) :: nv(ms)
    integer :: rd, i, n, st

    if (cx%deg.le.pm_tri_max_degree) then
      call pm_tri_rule(cx%deg, rd, cx%nrem, bq, wq, st)
    else
      ! Sub-triangle i at vertex i, then the inner one.
      call pm_tri_rule(cx%deg - pm_tri_max_degree, rd, n, b, wq, st)
      do i = 1, 3
        bq(:, (i - 1)*n + 1:i*n) = 0.5_dp*b(:, 1:n)
        bq(i, (i - 1)*n + 1:i*n) = 0.5_dp*(1 + b(i, 1:n))
        wq(i*n + 1:(i + 1)*n) = wq(1:n)
      end do
      bq(:, 3*n + 1:4*n) = 0.5_dp*(1 - b(:, 1:n))
      cx%nrem = 4*n
      wq(1:4*n) = 0.25_dp*wq(1:4*n)
    end if
    sc = 0.5_dp*norm2(cross3(cx%ps(:, 2) - cx%ps(:, 1), cx%ps(:, 3) - cx%ps(:, 1)))/pi4
    do i = 1, cx%nrem
      cx%yr(:, i) = matmul(cx%ps, bq(:, i))
      call pm_shape_eval(cx%p, bq(:, i), nv, st)
      cx%nr(i, 1:cx%m) = nv(1:cx%m)*(wq(i)*sc)
    end do

! Finished
    return
  end subroutine remainder_rule

end module pm_near
