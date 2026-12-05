! Non-touching near pairs: A, C over T = pt and B over an edge of T against the
! potentials of T' = ps, exact up to a smooth remainder (the even powers of ikR through
! the eighth in closed form, the rest by a rule on T').  The outer rules are collapsed
! from the vertex of T farthest from T' and panelled with sinh maps about the parameters
! where the rays pass closest to the edges of T', with breakpoints where they cross its
! face.  A thin T', whose shapes cancel in the closed forms (see shape_cond), is
! collapsed from its sharpest vertex instead: exact moments along each ray, a panelled
! rule across.

module pm_near
! Constants
  use pm_kinds, only: dp, pi4
! Interfaces
  use pm_shapes, only: pm_shape_eval, pm_shape_nodes
  use pm_quadrature, only: pm_tri_product_max_points, pm_tri_dunavant, pm_tri_product, &
       pm_sinh_rule, pm_sinh_max, pm_sinh_interval, pm_tri_table_max_degree, &
       pm_tri_product_max_degree, pm_flog, pm_gauss_1d
  use pm_static, only: pm_static_eval, pm_static_lanes
  use pm_geom, only: cross3, dist2, tri_normal, pt_tri, pt_tri_at, pt_seg_at, &
       seg_seg_at, seg_tri_at, seg_hits_at
  use pm_far, only: pm_eik

  implicit none

! Declare all entities private by default.
  private

! Declare the public entities.
  public :: pm_near_tri
  public :: pm_near_edge
  public :: pm_near_floor
  public :: pm_near_thin

! Constant definitions
! Centres per level, oscillation points per panel, points per remainder strip, the width
! below which a centre is active and the smallest width.
  integer, parameter :: max_centers = 12
  integer, parameter :: max_extra = 16
  integer, parameter :: rstrip = 32
  real(dp), parameter :: active_ratio = 0.5_dp
  real(dp), parameter :: min_width = 1.0e-15_dp
! Remainder degree p + (lg + 1)(1 + rem_tol kd) + rem_kd kd - rem_shift, lg = log10(1/tol),
! kd = |k| dmax over the pair (calibrated: a decade per degree at kd = 2.5, per 0.6 degree
! at 12); the
! floors of the arithmetic and of the cancellation cancel_eps (|k| diam)^6/720 of the
! static series.
  real(dp), parameter :: rem_tol = 0.07_dp
  real(dp), parameter :: rem_kd = 0.46_dp
  real(dp), parameter :: rem_shift = 3.0_dp
! Check of the remainder rule against the rule six degrees away; when it misses tol/10 the
! degree grows by the worst observed rate rem_rate (decades per degree), at most to 40.
  integer, parameter :: rem_step = 6
  real(dp), parameter :: rem_rate = 0.25_dp
  real(dp), parameter :: arith_eps = 3.0e-14_dp
  real(dp), parameter :: cancel_eps = 1.0e-15_dp
! A ray dl >= ray_far of its length from x: Gauss-Legendre of ceiling(mmax/2 + ray_exp/
! asinh(2 dl)) points, at most ray_gauss (R has no branch point inside the ellipse of foci
! 0, 1 and semi-minor axis dl).
  real(dp), parameter :: ray_far = 0.5_dp
  real(dp), parameter :: ray_exp = 20.0_dp
  integer, parameter :: ray_gauss = 25
! Growth of the shapes of T' from which the static series alone makes it thin
! (shape_cond), measured: below it the collapsed route gains under two decades.
  real(dp), parameter :: thin_gamma = 100.0_dp

! Type definitions
  type pair_ctx
    ! T, T', their unit normals, twice the area of T and |k|; remainder rule on T': nrem
    ! points yr and nr(i, j) = w_i N_j(yr(:, i)) |T'|/(4 pi); base order n and at most nj
    ! oscillation points per panel; thin: T' collapsed from its vertex ia_s (node
    ! exponents abc, twice its area a2s).
    real(dp) :: pt(3, 3), ps(3, 3), nt(3), ns(3), a2, ak, a2s
    real(dp) :: yr(3, pm_tri_product_max_points), nr(pm_tri_product_max_points, 10)
    complex(dp) :: k
    integer :: p, m, nrem, deg, n, nj, ia_s, abc(3, 10)
    logical :: want_c, thin
  end type pair_ctx

  type level
    ! Active sinh centres cen with widths wid, and breakpoints brk, on [0, 1].
    integer :: nc = 0, nb = 0
    real(dp) :: cen(max_centers), wid(max_centers), brk(4)
  end type level

contains

!=========================================================================================
! A_ij = int_T N_i int_T' g N_j in a and, with want_c, C_ij = int_T N_i int_T' dg/dn' N_j
! in c, i, j <= m = (p + 1)(p + 2)/2, by the collapsed rule of base order n; est_rem
! is the measured error of the remainder rule (Section remainder_check).

  pure subroutine pm_near_tri(pt, ps, p, k, tol, n, want_c, a, c, est_rem)
    implicit none

! Parameters
    real(dp), intent(in) :: pt(3, 3), ps(3, 3)
    integer, value :: p
    complex(dp), value :: k
    real(dp), value :: tol
    integer, value :: n
    logical, value :: want_c
    complex(dp), intent(out) :: a(:, :), c(:, :)
    real(dp), intent(out) :: est_rem

! Local variables
    type(pair_ctx) :: cx
    type(level) :: lv, lu
    real(dp) :: sv(pm_sinh_max), wv(pm_sinh_max), su(pm_sinh_max), wu(pm_sinh_max)
    real(dp) :: a0(3), eb(3), ec(3), e(3), xc(3), bary(3), dv(3), xs(3, 6)
    real(dp) :: xl(pm_static_lanes, 3), wl(pm_static_lanes), nvl(10, pm_static_lanes)
    real(dp) :: u, v, d, el, en, t
    complex(dp) :: s(pm_static_lanes, 10), sp(pm_static_lanes, 10)
    integer :: ia, ib, ic, l, j, iv, i0, ip, np, nvp, nup, st, iv1, iu1
    logical :: hit

    call setup(pt, ps, p, k, tol, n, want_c, cx)
    xs(:, 1:3) = pt
    do l = 1, 3
      call pt_tri_at(ps(:, l), pt, xs(:, 3 + l), d)
    end do
    call remainder_check(cx, tol, 6, xs, est_rem)
    a(1:cx%m, 1:cx%m) = 0
    if (want_c) c(1:cx%m, 1:cx%m) = 0

    ! Apex a0: the vertex of T farthest from T'; rays from it to the edge (b, c).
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

    ! v-level: for each edge of T', the rays through the point of T closest to it, through
    ! its point closest to the apex and through its closest point to the edge (b, c); the
    ! rays through the projected vertices of T' and along the edges from b and c; at their
    ! widths in v.  A breakpoint where (b, c) crosses the face of T'.
    lv%nc = 0
    lv%nb = 0
    call add_center(lv, 0.0_dp, pt_tri(pt(:, ib), ps)/el)
    call add_center(lv, 1.0_dp, pt_tri(pt(:, ic), ps)/el)
    do l = 1, 3
      call seg_tri_at(ps(:, l), ps(:, mod(l, 3) + 1), pt, xc, d)
      call collapsed(xc - a0, eb, ec, cx%nt, u, v)
      if (u.gt.1.0e-6_dp) call add_center(lv, v, d/(max(u, 0.1_dp)*el))
      call pt_seg_at(a0, ps(:, l), ps(:, mod(l, 3) + 1), xc, d)
      call collapsed(xc - a0, eb, ec, cx%nt, u, v)
      if (u.gt.1.0e-6_dp) call add_center(lv, v, d/(max(u, 0.1_dp)*el))
      call seg_seg_at(pt(:, ib), pt(:, ic), ps(:, l), ps(:, mod(l, 3) + 1), v, t, d)
      call add_center(lv, v, d/el)
      d = dot_product(ps(:, l) - a0, cx%nt)
      call collapsed(ps(:, l) - d*cx%nt - a0, eb, ec, cx%nt, u, v)
      if (u.gt.1.0e-6_dp .and. u.lt.1 .and. v.gt.0 .and. v.lt.1) then
        call add_center(lv, v, abs(d)/(max(u, 0.1_dp)*el))
      end if
    end do
    call seg_hits_at(pt(:, ib), pt(:, ic), ps, xc, hit)
    if (hit) call add_break(lv, norm2(xc - pt(:, ib))/el)
    ! Each rule in chunks of whole sub-intervals that fit its arrays (iv1, iu1: the next).
    iv1 = 1
    do while (iv1.gt.0)
      call line_rule(cx, lv, cx%ak*el, sv, wv, nvp, iv1)
      do iv = 1, nvp
        v = sv(iv)
        e = (1 - v)*eb + v*ec
        en = norm2(e)
        ! u-level: the closest approach of the ray to T' and to each of its edges, and its
        ! face crossing.
        lu%nc = 0
        lu%nb = 0
        call seg_tri_at(a0, a0 + e, ps, xc, d)
        call add_center(lu, min(max(dot_product(xc - a0, e)/(en*en), 0.0_dp), 1.0_dp), &
             d/en)
        do l = 1, 3
          call seg_seg_at(a0, a0 + e, ps(:, l), ps(:, mod(l, 3) + 1), u, t, d)
          call add_center(lu, u, d/en)
        end do
        call seg_hits_at(a0, a0 + e, ps, xc, hit)
        if (hit) call add_break(lu, norm2(xc - a0)/en)
        iu1 = 1
        do while (iu1.gt.0)
          call line_rule(cx, lu, cx%ak*en, su, wu, nup, iu1)
          do i0 = 1, nup, pm_static_lanes
            np = min(pm_static_lanes, nup - i0 + 1)
            do ip = 1, np
              u = su(i0 + ip - 1)
              xl(ip, :) = a0 + u*e
              bary(ia) = 1 - u
              bary(ib) = u*(1 - v)
              bary(ic) = u*v
              wl(ip) = cx%a2*u*wu(i0 + ip - 1)*wv(iv)
              call pm_shape_eval(cx%p, bary, nvl(:, ip), st)
            end do
            do ip = np + 1, pm_static_lanes
              xl(ip, :) = xl(np, :)
            end do
            call potentials(cx, np, xl, s, sp)
            do ip = 1, np
              do j = 1, cx%m
                a(1:cx%m, j) = a(1:cx%m, j) + (wl(ip)*s(ip, j))*nvl(1:cx%m, ip)
                if (want_c) c(1:cx%m, j) = c(1:cx%m, j) + &
                     (wl(ip)*sp(ip, j))*nvl(1:cx%m, ip)
              end do
            end do
          end do
        end do
      end do
    end do

! Finished
    return
  end subroutine pm_near_tri


!=========================================================================================
! B_ij = int_(edge l of T) N_i int_T' g N_j in b (arc length; edge l from pt(:, l + 1) to
! pt(:, l + 2), cyclic), i, j <= (p + 1)(p + 2)/2, by the panelled rule of base order n;
! est_rem is the measured error of the remainder rule.

  pure subroutine pm_near_edge(pt, l, ps, p, k, tol, n, b, est_rem)
    implicit none

! Parameters
    real(dp), intent(in) :: pt(3, 3)
    integer, value :: l
    real(dp), intent(in) :: ps(3, 3)
    integer, value :: p
    complex(dp), value :: k
    real(dp), value :: tol
    integer, value :: n
    complex(dp), intent(out) :: b(:, :)
    real(dp), intent(out) :: est_rem

! Local variables
    type(pair_ctx) :: cx
    type(level) :: lv
    real(dp) :: su(pm_sinh_max), wu(pm_sinh_max), e0(3), e(3), xc(3), bary(3)
    real(dp) :: xl(pm_static_lanes, 3), wl(pm_static_lanes), nvl(10, pm_static_lanes)
    real(dp) :: u, t, d, el, xs(3, 3)
    complex(dp) :: s(pm_static_lanes, 10), sp(pm_static_lanes, 10)
    integer :: ia, ib, j, i0, ip, np, nup, st, iu1
    logical :: hit

    call setup(pt, ps, p, k, tol, n, .false., cx)
    b(1:cx%m, 1:cx%m) = 0
    ia = 1 + mod(l, 3)
    ib = 1 + mod(ia, 3)
    e0 = pt(:, ia)
    e = pt(:, ib) - e0
    el = norm2(e)
    lv%nc = 0
    lv%nb = 0
    call seg_tri_at(e0, e0 + e, ps, xc, d)
    call add_center(lv, min(max(dot_product(xc - e0, e)/(el*el), 0.0_dp), 1.0_dp), d/el)
    xs(:, 1) = e0
    xs(:, 2) = e0 + e
    xs(:, 3) = e0 + min(max(dot_product(xc - e0, e)/(el*el), 0.0_dp), 1.0_dp)*e
    call remainder_check(cx, tol, 3, xs, est_rem)
    do j = 1, 3
      call seg_seg_at(e0, e0 + e, ps(:, j), ps(:, mod(j, 3) + 1), u, t, d)
      call add_center(lv, u, d/el)
    end do
    call seg_hits_at(e0, e0 + e, ps, xc, hit)
    if (hit) call add_break(lv, norm2(xc - e0)/el)
    iu1 = 1
    do while (iu1.gt.0)
      call line_rule(cx, lv, cx%ak*el, su, wu, nup, iu1)
      do i0 = 1, nup, pm_static_lanes
        np = min(pm_static_lanes, nup - i0 + 1)
        do ip = 1, np
          u = su(i0 + ip - 1)
          xl(ip, :) = e0 + u*e
          bary = 0
          bary(ia) = 1 - u
          bary(ib) = u
          wl(ip) = el*wu(i0 + ip - 1)
          call pm_shape_eval(cx%p, bary, nvl(:, ip), st)
        end do
        do ip = np + 1, pm_static_lanes
          xl(ip, :) = xl(np, :)
        end do
        call potentials(cx, np, xl, s, sp)
        do ip = 1, np
          do j = 1, cx%m
            b(1:cx%m, j) = b(1:cx%m, j) + (wl(ip)*s(ip, j))*nvl(1:cx%m, ip)
          end do
        end do
      end do
    end do

! Finished
    return
  end subroutine pm_near_edge


!=========================================================================================
! Accuracy floor of the potentials: tol/10 for the remainder rule, the arithmetic, the
! cancellation of the static series, or that of the shapes of T' in the closed forms
! through it unless T' takes the collapsed route.

  pure real(dp) function pm_near_floor(pt, ps, p, k, tol)
    implicit none

! Parameters
    real(dp), intent(in) :: pt(3, 3), ps(3, 3)
    integer, value :: p
    complex(dp), value :: k
    real(dp), value :: tol

! Local variables
    real(dp) :: dm, sh
    logical :: thin

    dm = max(maxval(norm2(pt - pt(:, [2, 3, 1]), dim=1)), &
         maxval(norm2(ps - ps(:, [2, 3, 1]), dim=1)))
    call shape_cond(pt, ps, p, k, tol, sh, thin)
    if (thin) sh = 0
    pm_near_floor = max(0.1_dp*tol, arith_eps, sh, &
         cancel_eps*max(1.0_dp, (abs(k)*dm)**6/720))

! Finished
    return
  end function pm_near_floor


!=========================================================================================
! True when T' = ps is thin at tol (shape_cond).

  pure logical function pm_near_thin(pt, ps, p, k, tol)
    implicit none

! Parameters
    real(dp), intent(in) :: pt(3, 3), ps(3, 3)
    integer, value :: p
    complex(dp), value :: k
    real(dp), value :: tol

! Local variables
    real(dp) :: cf

    call shape_cond(pt, ps, p, k, tol, cf, pm_near_thin)

! Finished
    return
  end function pm_near_thin


!=========================================================================================
! Cancellation of the shapes of T' in the closed forms, cancel_eps c, c = (diam' diam/
! 2|T'|)^(p + 1) the growth of their affine factors (diam the larger diameter of the pair,
! diam' that of T'), grown by the static series to cf = cancel_eps c sum_(q <= 3)
! (|k| dmax)^(2q)/(2q)!.  T' is thin when cancel_eps c passes tol/10, or cf does with c
! above thin_gamma.

  pure subroutine shape_cond(pt, ps, p, k, tol, cf, thin)
    implicit none

! Parameters
    real(dp), intent(in) :: pt(3, 3), ps(3, 3)
    integer, value :: p
    complex(dp), value :: k
    real(dp), value :: tol
    real(dp), intent(out) :: cf
    logical, intent(out) :: thin

! Local variables
    real(dp) :: dm, ds, c, x2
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
    thin = cancel_eps*c.gt.0.1_dp*tol .or. (cf.gt.0.1_dp*tol .and. c.gt.thin_gamma)

! Finished
    return
  end subroutine shape_cond


!=========================================================================================
! Pair context: geometry, orders (n and the oscillation points of the pair diameter) and
! the remainder rule of T' at the model degree for the phase range |k| dmax, dmax the
! largest distance between vertices of the pair, capped at the largest rule so that the
! check compares two different rules there.

  pure subroutine setup(pt, ps, p, k, tol, n, want_c, cx)
    implicit none

! Parameters
    real(dp), intent(in) :: pt(3, 3), ps(3, 3)
    integer, value :: p
    complex(dp), value :: k
    real(dp), value :: tol
    integer, value :: n
    logical, value :: want_c
    type(pair_ctx), intent(out) :: cx

! Local variables
    real(dp) :: dmax, cf, ang(3), d1(3), d2(3)
    integer :: i, j, st

    cx%pt = pt
    cx%ps = ps
    cx%nt = tri_normal(pt)
    cx%ns = tri_normal(ps)
    cx%a2 = norm2(cross3(pt(:, 2) - pt(:, 1), pt(:, 3) - pt(:, 1)))
    cx%a2s = norm2(cross3(ps(:, 2) - ps(:, 1), ps(:, 3) - ps(:, 1)))
    ! A thin T' is collapsed from its sharpest vertex.
    call shape_cond(pt, ps, p, k, tol, cf, cx%thin)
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
    cx%n = min(max(n, 1), 32)
    dmax = 0
    do i = 1, 3
      do j = 1, 3
        dmax = max(dmax, norm2(pt(:, i) - ps(:, j)))
      end do
    end do
    cx%nj = min(max_extra, ceiling(0.5_dp*cx%ak*dmax))
    cx%deg = min(pm_tri_product_max_degree, cx%p + ceiling((log10(1/tol) + 1)* &
         (1 + rem_tol*cx%ak*dmax) + rem_kd*cx%ak*dmax - rem_shift))
    call remainder_rule(cx)

! Finished
    return
  end subroutine setup


!=========================================================================================
! Collapsed coordinates (u, v) of the point r = u ((1 - v) eb + v ec) of the triangle
! (0, eb, ec) with unit normal nt.

  pure subroutine collapsed(r, eb, ec, nt, u, v)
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
  end subroutine collapsed


!=========================================================================================
! Adds the sinh centre cen of width wid to lv when active and not within the width of a
! centre already there (the narrower one stays).

  pure subroutine add_center(lv, cen, wid)
    implicit none

! Parameters
    type(level), intent(inout) :: lv
    real(dp), value :: cen, wid

! Local variables
    integer :: i

    if (.not.(wid.lt.active_ratio) .or. lv%nc.ge.max_centers) return
    do i = 1, lv%nc
      if (abs(cen - lv%cen(i)).le.max(wid, lv%wid(i))) then
        if (wid.lt.lv%wid(i)) then
          lv%cen(i) = cen
          lv%wid(i) = wid
        end if
        return
      end if
    end do
    lv%nc = lv%nc + 1
    lv%cen(lv%nc) = cen
    lv%wid(lv%nc) = wid

! Finished
    return
  end subroutine add_center


!=========================================================================================
! Adds the breakpoint b to lv when inside (0, 1).

  pure subroutine add_break(lv, b)
    implicit none

! Parameters
    type(level), intent(inout) :: lv
    real(dp), value :: b

    if (b.gt.0 .and. b.lt.1 .and. lv%nb.lt.size(lv%brk)) then
      lv%nb = lv%nb + 1
      lv%brk(lv%nb) = b
    end if

! Finished
    return
  end subroutine add_break


!=========================================================================================
! Rule s, ws on [0, 1] for the level lv: sub-intervals bounded by the breakpoints and the
! midpoints between the centres that fall inside (a centre may lie outside [0, 1]), each
! sinh-mapped about its nearest centre (plain Gauss-Legendre without centres) with panels
! and oscillation points for the phase ak; the sub-intervals from i1 on that fit s, i1
! then the next (0 after the last).

  pure subroutine line_rule(cx, lv, ak, s, ws, nk, i1)
    implicit none

! Parameters
    type(pair_ctx), intent(in) :: cx
    type(level), intent(in) :: lv
    real(dp), value :: ak
    real(dp), intent(out) :: s(:), ws(:)
    integer, intent(out) :: nk
    integer, intent(inout) :: i1

! Local variables
    real(dp) :: cen(max_centers), wid(max_centers), bd(max_centers + 6), c, h, t, best, d
    integer :: nb, i, j, np, jn

    ! Centres sorted; bounds 0, 1, the breakpoints and the midpoints, sorted.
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
    do i = 1, lv%nb
      nb = nb + 1
      bd(nb) = lv%brk(i)
    end do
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
      ! The nearest centre to the sub-interval.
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
      call pm_sinh_rule(cx%n, cx%nj, ak, bd(i), bd(i + 1), c, h, jn.gt.0, s(nk + 1:), &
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
  end subroutine line_rule


!=========================================================================================
! Potentials S_j = int_T' g N_j and, with want_c, S'_j = int_T' dg/dn' N_j at x: the terms
! 1/R .. R^5 and w/R^3 .. w R^5 (w = (x - y).n') of the even powers of ikR in closed form,
! the remainders (e^z - 1 - z^2/2 - z^4/24 - z^6/720)/R and
! w ((1 - z) e^z - 1 + z^2/2 + z^4/8 + z^6/144 + z^8/5760)/R^3, z = ikR, by the rule on T'
! in strips.

  pure subroutine potentials(cx, np, xl, s, sp)
    implicit none

! Parameters
    type(pair_ctx), intent(in) :: cx
    integer, value :: np
    real(dp), intent(in) :: xl(pm_static_lanes, 3)
    complex(dp), intent(out) :: s(pm_static_lanes, 10), sp(pm_static_lanes, 10)

! Local variables
    real(dp) :: s0(pm_static_lanes, 10), sr(pm_static_lanes, 3, 10)
    real(dp) :: sd(pm_static_lanes, 10), s0t(10), srt(3, 10), sdt(10)
    real(dp) :: x(3), w, r(rstrip), er(rstrip), ei(rstrip)
    real(dp), dimension(rstrip) :: ur, ui, ar, ai, br, bi, cr, ci
    real(dp) :: k2, k2i, kr, ki, wr3
    complex(dp) :: kk2
    integer :: m, i0, ns, i, j, ip

    m = cx%m
    if (cx%thin) then
      do ip = 1, np
        call thin_static(cx, xl(ip, :), s0t, srt, sdt)
        s0(ip, 1:m) = s0t(1:m)
        sr(ip, 1:3, 1:m) = srt(1:3, 1:m)
        sd(ip, 1:m) = sdt(1:m)
      end do
    else
      call pm_static_eval(xl, cx%ps, cx%p, cx%abc, s0, sr, sd)
    end if
    kk2 = cx%k*cx%k
    do ip = 1, np
      x = xl(ip, :)
      w = dot_product(x - cx%ps(:, 1), cx%ns)
      s(ip, 1:m) = (s0(ip, 1:m) + kk2*(-0.5_dp*sr(ip, 1, 1:m) + kk2*(sr(ip, 2, 1:m)/24 - &
           kk2*sr(ip, 3, 1:m)/720)))/pi4
      if (cx%want_c) sp(ip, 1:m) = (sd(ip, 1:m) + w*kk2*(0.5_dp*s0(ip, 1:m) + &
           kk2*(-0.125_dp*sr(ip, 1, 1:m) + kk2*(sr(ip, 2, 1:m)/144 - &
           kk2*sr(ip, 3, 1:m)/5760))))/pi4
      if (cx%ak.le.0) cycle

    ! The strips in real and imaginary parts, as in pm_far: u = z^2 = -k^2 R^2 and, of the
    ! remainders, a = (e^z - 1 - u/2 - u^2/24 - u^3/720)/R and
    ! c = w ((1 - z) e^z - 1 + u/2 + u^2/8 + u^3/144 + u^4/5760)/R^3 with z = ikR.
    kr = real(cx%k, dp)
    ki = aimag(cx%k)
    k2 = real(kk2, dp)
    k2i = aimag(kk2)
    do i0 = 1, cx%nrem, rstrip
      ns = min(rstrip, cx%nrem - i0 + 1)
      do i = 1, ns
        r(i) = sqrt(dist2(x, cx%yr(:, i0 + i - 1)))
      end do
      call pm_eik(cx%k, r, ns, er, ei)
      do i = 1, ns
        ur(i) = -k2*r(i)*r(i)
        ui(i) = -k2i*r(i)*r(i)
        br(i) = 1.0_dp/24 + ur(i)/720
        bi(i) = ui(i)/720
        cr(i) = 0.5_dp + ur(i)*br(i) - ui(i)*bi(i)
        ci(i) = ur(i)*bi(i) + ui(i)*br(i)
        ar(i) = (er(i) - 1.0_dp - (ur(i)*cr(i) - ui(i)*ci(i)))/r(i)
        ai(i) = (ei(i) - (ur(i)*ci(i) + ui(i)*cr(i)))/r(i)
      end do
      do j = 1, m
        s(ip, j) = s(ip, j) + cmplx(dot_product(ar(1:ns), cx%nr(i0:i0 + ns - 1, j)), &
             dot_product(ai(1:ns), cx%nr(i0:i0 + ns - 1, j)), dp)
      end do
      if (.not.cx%want_c) cycle
      do i = 1, ns
        br(i) = 1.0_dp/144 + ur(i)/5760
        bi(i) = ui(i)/5760
        cr(i) = 0.125_dp + ur(i)*br(i) - ui(i)*bi(i)
        ci(i) = ur(i)*bi(i) + ui(i)*br(i)
        br(i) = 0.5_dp + ur(i)*cr(i) - ui(i)*ci(i)
        bi(i) = ur(i)*ci(i) + ui(i)*cr(i)
        cr(i) = 1.0_dp + ki*r(i)                      ! 1 - z = 1 + ki R - i kr R
        ci(i) = -kr*r(i)
        wr3 = w/(r(i)*r(i)*r(i))
        ar(i) = wr3*(cr(i)*er(i) - ci(i)*ei(i) - 1.0_dp + ur(i)*br(i) - ui(i)*bi(i))
        ai(i) = wr3*(cr(i)*ei(i) + ci(i)*er(i) + ur(i)*bi(i) + ui(i)*br(i))
      end do
      do j = 1, m
        sp(ip, j) = sp(ip, j) + cmplx(dot_product(ar(1:ns), cx%nr(i0:i0 + ns - 1, j)), &
             dot_product(ai(1:ns), cx%nr(i0:i0 + ns - 1, j)), dp)
      end do
      end do
    end do

! Finished
    return
  end subroutine potentials


!=========================================================================================
! The static potentials of a thin T' (as pm_static_eval): T' collapsed from its vertex
! c = ps(:, ia_s), y = c + u ((1 - v) e_b + v e_c), Jacobian 2|T'| u; along each ray the
! moments int u^m R^q du (q = -3, -1, 1, 3, 5) are exact (ray_moments) against the shapes
! as polynomials in u (ray_shapes); across, a rule of the level about the far edge's
! closest point to x, the rays through the projection of x and along the sides.

  pure subroutine thin_static(cx, x, s0, sr, sd)
    implicit none

! Parameters
    type(pair_ctx), intent(in) :: cx
    real(dp), intent(in) :: x(3)
    real(dp), intent(out) :: s0(10), sr(3, 10), sd(10)

! Local variables
    type(level) :: lv
    real(dp) :: sv(4*pm_sinh_interval), wv(4*pm_sinh_interval)
    real(dp) :: c(3), e(3), eb(3), ec(3), xc(3), xp(3)
    real(dp) :: d(3), pv(3), cf(0:3, 10), mo(0:10, 5), w, el, dd, ux, vx, rate, v, sc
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
    ! Centres: the far edge's closest point, the sides, the ray through the projection.
    lv%nc = 0
    lv%nb = 0
    call pt_seg_at(x, cx%ps(:, ib), cx%ps(:, ic), xc, dd)
    call add_center(lv, dot_product(xc - cx%ps(:, ib), e)/(el*el), dd/el)
    call pt_seg_at(x, c, cx%ps(:, ib), xc, dd)
    call add_center(lv, 0.0_dp, dd/el)
    call pt_seg_at(x, c, cx%ps(:, ic), xc, dd)
    call add_center(lv, 1.0_dp, dd/el)
    xp = x - w*cx%ns
    call collapsed(xp - c, eb, ec, cx%ns, ux, vx)
    if (ux.gt.1.0e-6_dp .and. vx.gt.0 .and. vx.lt.1) then
      pv = c + (1 - vx)*eb + vx*ec
      call pt_seg_at(x, c, pv, xc, dd)
      rate = norm2(cross3(e, pv - c))/norm2(pv - c)*min(ux, 1.0_dp)
      call add_center(lv, vx, dd/max(rate, min_width))
    end if
    ! Four centres, no breakpoints: at most four sub-intervals, all in sv, wv.
    iv1 = 1
    call line_rule(cx, lv, cx%ak*el, sv, wv, nv, iv1)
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
! Moments mo(m, iq) = int_0^1 u^m R^q du, R^2 = a u^2 + b u + cc = a (u - u*)^2 + rho2
! with the end values r0, r1 and the least squared distance rho2 (from the vectors: the
! sums cancel near the line), for q = -3 (iq = 1, with want3), -1, 1, 3, 5 and m <= mmax,
! by (m + q + 2) a I(m+1) = [u^m R^(q+2)]_0^1 - (m + q/2 + 1) b I(m) - m cc I(m-1) from
! stable bases.  The recurrence loses a factor of the distance over the length of the ray
! per step, so a ray at least ray_far of its length from x (the branch points of R as far
! from [0, 1]) takes Gauss-Legendre (B32).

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
    ! q = -1: the log of the end distances in the form that does not cancel.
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
    ! q = -3: base without cancellation, m = 1 from the m = 0 identity, m = 2 from R^2.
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
! Shapes of order p along the ray at v as polynomials cf(a, j) u^a: the local barycentrics
! 1 - u, (1 - v) u, v u at the vertices ia, ib, ic and the nodal products of pm_shapes.

  pure subroutine ray_shapes(p, m, abc, ia, ib, ic, v, cf)
    implicit none

! Parameters
    integer, value :: p, m, ia, ib, ic
    integer, intent(in) :: abc(3, 10)
    real(dp), value :: v
    real(dp), intent(out) :: cf(0:3, 10)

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
! Rule on T' for the remainders of degree cx%deg (at most 40): points yr(:, i) and
! weights times shapes nr(i, j) = w_i N_j(yr(:, i)) |T'|/(4 pi).

  pure subroutine remainder_rule(cx)
    implicit none

! Parameters
    type(pair_ctx), intent(inout) :: cx

! Local variables
    real(dp) :: bq(3, pm_tri_product_max_points), wq(pm_tri_product_max_points), sc
    real(dp) :: nv(10)
    integer :: rd, i, st

    if (cx%deg.le.pm_tri_table_max_degree) then
      call pm_tri_dunavant(cx%deg, rd, cx%nrem, bq, wq, st)
    else
      call pm_tri_product(cx%deg, rd, cx%nrem, bq, wq, st)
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


!=========================================================================================
! Error est of the remainder rule at the nx sample points xs: the change to the rule
! rem_step degrees away (above, or below at the cap) relative to the potentials.  When it
! misses tol/10 the degree grows by the rate rem_rate, at most to the cap, and est is
! remeasured.

  pure subroutine remainder_check(cx, tol, nx, xs, est)
    implicit none

! Parameters
    type(pair_ctx), intent(inout) :: cx
    real(dp), value :: tol
    integer, value :: nx
    real(dp), intent(in) :: xs(3, nx)
    real(dp), intent(out) :: est

! Local variables
    type(pair_ctx) :: cx2
    complex(dp) :: s(pm_static_lanes, 10), sp(pm_static_lanes, 10)
    complex(dp) :: s2(pm_static_lanes, 10), sp2(pm_static_lanes, 10)
    real(dp) :: xl(pm_static_lanes, 3)
    integer :: i, pass

    est = 0
    if (cx%ak.le.0) return
    do pass = 1, 2
      cx2 = cx
      cx2%deg = merge(cx%deg + rem_step, cx%deg - rem_step, &
           cx%deg + rem_step.le.pm_tri_product_max_degree)
      call remainder_rule(cx2)
      est = 0
      do i = 1, min(nx, pm_static_lanes)
        xl(i, :) = xs(:, i)
      end do
      do i = nx + 1, pm_static_lanes
        xl(i, :) = xs(:, nx)
      end do
      call potentials(cx, min(nx, pm_static_lanes), xl, s, sp)
      call potentials(cx2, min(nx, pm_static_lanes), xl, s2, sp2)
      do i = 1, min(nx, pm_static_lanes)
        est = max(est, maxval(abs(s2(i, 1:cx%m) - s(i, 1:cx%m)))/ &
             max(maxval(abs(s(i, 1:cx%m))), tiny(1.0_dp)))
        if (cx%want_c) est = max(est, maxval(abs(sp2(i, 1:cx%m) - sp(i, 1:cx%m)))/ &
             max(maxval(abs(sp(i, 1:cx%m))), tiny(1.0_dp)))
      end do
      if (est.le.0.1_dp*tol .or. cx%deg.ge.pm_tri_product_max_degree) exit
      cx%deg = min(pm_tri_product_max_degree, &
           cx%deg + ceiling(log10(est/(0.1_dp*tol))/rem_rate))
      call remainder_rule(cx)
    end do

! Finished
    return
  end subroutine remainder_check

end module pm_near
