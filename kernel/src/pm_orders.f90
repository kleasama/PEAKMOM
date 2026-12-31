! Frozen a-priori orders of the planar routes, fast preset, order options.  Handbook
! ch:orders.

module pm_orders
! Constants
  use pm_kinds, only: dp, pi4
! Interfaces
  use pm_geom, only: cross3, tri_diam, tri_radius
  use pm_quadrature, only: pm_gauss_max_n

  implicit none

! Private by default.
  private

! Public entities.
  public :: pm_opts, opts_ok
  public :: route_order, far_degree, touch_order, pm_fast_order
  public :: route_near, route_rem, route_point, route_nedge
  public :: frz_rclose, r_far_edge, far_ratio, far_sphere, pw_less
  public :: pm_pair_order_max, pm_point_order_max

! Constant definitions
! Frozen orders: 1e-6 on good and fair triangles (handbook tab:fixed, tab:band).
!   frz_near(band, p)        base order of the near triangle route at distance/diam
!                            >= frz_rclose; frz_nedge below
!   frz_nedge(p)             base order of the near edge route (at least frz_near)
!   frz_point                Gauss points of the point route
!   frz_self(p), _edge, _vertex(p)  touching order by shared vertices 3, 2, 1
!   add_edge(p)              added to frz_edge in the last band
!   add_sharp                added to frz_vertex for sharp_vertex: height/diam below
!                            sharp_h, or angle of the triangles below acos(sharp_cos)
!   frz_rem(band, p)         near remainder rule degree; above 40: 40 less, on 4
!                            congruent sub-triangles of T'
!   frz_far(band, col, p)    far rule degree; lossy k: band >= frz_lossy,
!                            plus add_lossy(col)
!   frz_fedge(band)          far edge rule degree (nL sums edge terms that cancel)
!   add_fedge(p)             added at order p; far edge degree caps at 40
! band = 1 + count(|k| diam > frz_kd); col = 1 + count(distance/diam >= frz_r).
  integer, parameter :: frz_near(6, 3) = reshape([10, 10, 10, 12, 12, 12, &
       14, 14, 14, 14, 12, 12, 16, 16, 16, 16, 16, 16], [6, 3])
  integer, parameter :: frz_nedge(3) = [12, 12, 16], frz_point = 10
  real(dp), parameter :: frz_rclose = 0.01_dp
  integer, parameter :: frz_self(3) = [8, 8, 10], frz_edge = 16, &
       frz_vertex(3) = [10, 12, 14], add_sharp = 4, add_edge(3) = [0, 4, 4]
  real(dp), parameter :: sharp_h = 0.29_dp, sharp_cos = 0.87_dp
  real(dp), parameter :: frz_kd(5) = [1.0_dp, 2.0_dp, 4.0_dp, 8.0_dp, 16.0_dp]
  integer, parameter :: frz_rem(6, 3) = reshape([6, 8, 10, 20, 34, 66, &
       10, 12, 14, 21, 36, 70, 14, 16, 18, 25, 66, 74], [6, 3])
  real(dp), parameter :: frz_r(6) = [0.35_dp, 0.5_dp, 0.75_dp, 1.0_dp, 1.5_dp, 3.0_dp]
  integer, parameter :: frz_far(6, 7, 3) = reshape([ &
       26, 26, 26, 28, 32, 34, 20, 20, 20, 22, 24, 28, 14, 14, 17, 18, 24, 28, &
       10, 12, 12, 17, 24, 28, 9, 9, 10, 17, 24, 28, 8, 8, 10, 17, 24, 28, &
       5, 6, 10, 17, 24, 28, 30, 30, 30, 30, 32, 34, 22, 22, 22, 24, 24, 28, &
       17, 17, 18, 20, 24, 28, 13, 13, 14, 17, 24, 28, 12, 12, 12, 17, 24, 28, &
       10, 10, 12, 17, 24, 28, 8, 8, 10, 17, 24, 28, 36, 36, 36, 36, 36, 36, &
       26, 26, 26, 26, 28, 30, 20, 20, 20, 22, 24, 30, 17, 17, 17, 17, 24, 30, &
       14, 14, 14, 17, 24, 30, 13, 13, 13, 17, 24, 30, 10, 10, 12, 17, 24, 30], [6, 7, 3])
  integer, parameter :: frz_fedge(6) = [28, 28, 28, 32, 32, 36]
  integer, parameter :: add_fedge(3) = [0, 8, 16]
  integer, parameter :: frz_lossy = 3
  integer, parameter :: add_lossy(7) = [4, 2, 2, 2, 2, 0, 0]
! Routes of route_order.
  integer, parameter :: route_near = 1, route_rem = 2, route_point = 3, route_nedge = 4
! Distance ratio of far_degree that selects the far edge row frz_fedge.
  real(dp), parameter :: r_far_edge = -1.0_dp
! Far from distance/diameter far_ratio; bounding-sphere gap from far_sphere.
  real(dp), parameter :: far_ratio = 0.25_dp
  real(dp), parameter :: far_sphere = 4.0_dp
! Plane wave: collapsed order below pm_pw_order (curved rules need all of it).
  integer, parameter :: pw_less = 2
! Fast preset below this |k| diam, else the frozen orders (curved: fast_kd).
  real(dp), parameter :: fast_kd = 4.0_dp
! Fast preset: least far rule degree by col (frz_r); far edges: col 1.  Added for a
! sharp_vertex: fast_sharp.
  integer, parameter :: fast_far(7) = [14, 10, 8, 0, 0, 0, 0], fast_sharp = 2
! Max forced order: pair (touching and near outer orders cap at 32), point and plane wave.
  integer, parameter :: pm_pair_order_max = 32, pm_point_order_max = pm_gauss_max_n

! Type definitions
! order: 0 frozen table, > 0 that order on every route but the near remainder.
! fast: fast preset; order of pm_fast_order, raised by fast_far, fast_sharp.
  type pm_opts
    integer :: order = 0
    logical :: fast = .false.
  end type pm_opts

contains

!=========================================================================================
! True if order is 0 to omax.

  pure logical function opts_ok(o, omax)
    implicit none

! Parameters
    type(pm_opts), intent(in) :: o
    integer, value :: omax

    opts_ok = o%order.ge.0 .and. o%order.le.omax

! Finished
    return
  end function opts_ok


!=========================================================================================
! Near triangle, near edge, remainder, point order at |k| diam kd: opts%order if
! positive (not the remainder), else the frozen table.

  pure integer function route_order(opts, route, kd, p)
    implicit none

! Parameters
    type(pm_opts), intent(in) :: opts
    integer, value :: route, p
    real(dp), value :: kd

! Local variables
    integer :: band

    route_order = opts%order
    if (opts%order.gt.0 .and. route.ne.route_rem) return
    band = count(kd.gt.frz_kd) + 1
    select case (route)
    case (route_near)
      route_order = frz_near(band, p)
    case (route_nedge)
      route_order = max(frz_near(band, p), frz_nedge(p))
    case (route_rem)
      route_order = frz_rem(band, p)
    case default
      route_order = frz_point
    end select

! Finished
    return
  end function route_order


!=========================================================================================
! Far degree at |k| diam kd, distance ratio r: opts%order if positive (fast: at least
! fast_far), else frz_far; r < 0 (r_far_edge): frz_fedge.

  pure integer function far_degree(opts, kd, r, p, lossy)
    implicit none

! Parameters
    type(pm_opts), intent(in) :: opts
    real(dp), value :: kd, r
    integer, value :: p
    logical, value :: lossy

! Local variables
    integer :: band, col

    col = count(r.ge.frz_r) + 1
    far_degree = opts%order
    if (opts%fast) far_degree = max(opts%order, fast_far(col))
    if (opts%order.gt.0) return
    if (r.lt.0) then
      far_degree = min(frz_fedge(count(kd.gt.frz_kd) + 1) + add_fedge(p), 40)
    else
      band = max(count(kd.gt.frz_kd) + 1, merge(frz_lossy, 1, lossy))
      far_degree = frz_far(band, col, p) + merge(add_lossy(col), 0, lossy)
    end if

! Finished
    return
  end function far_degree


!=========================================================================================
! Touching order of pt, ps (shared vertices exactly equal) at |k| diam kd: opts%order if
! positive, else frz_self, frz_edge (last band: add_edge), frz_vertex by the number of
! shared vertices.  More for a sharp_vertex: add_sharp, fast fast_sharp.

  pure integer function touch_order(opts, pt, ps, p, kd)
    implicit none

! Parameters
    type(pm_opts), intent(in) :: opts
    real(dp), intent(in) :: pt(3, 3), ps(3, 3)
    integer, value :: p
    real(dp), value :: kd

! Local variables
    integer :: i, j, l, it, js

    touch_order = opts%order
    if (opts%order.gt.0 .and. .not.opts%fast) return
    l = 0
    it = 1
    js = 1
    do i = 1, 3
      do j = 1, 3
        if (sum(abs(pt(:, i) - ps(:, j))).gt.0.0_dp) cycle
        l = l + 1
        it = i
        js = j
      end do
    end do
    if (opts%order.eq.0) then
      if (l.eq.3) touch_order = frz_self(p)
      if (l.eq.2) touch_order = frz_edge + merge(add_edge(p), 0, kd.gt.frz_kd(5))
      if (l.eq.1) touch_order = frz_vertex(p)
    end if
    if (l.ne.1) return
    if (sharp_vertex(pt, it, ps, js)) touch_order = touch_order + &
         merge(fast_sharp, add_sharp, opts%fast)

! Finished
    return
  end function touch_order


!=========================================================================================
! True if pt, ps with the common vertex pt(:, i) = ps(:, j) need add_sharp: one is thin
! (height/diam < sharp_h) or their least angle at the vertex is below acos(sharp_cos).
! Least angle: side to side, or side of one to its projection inside the other.

  pure logical function sharp_vertex(pt, i, ps, j)
    implicit none

! Parameters
    real(dp), intent(in) :: pt(3, 3), ps(3, 3)
    integer, value :: i, j

! Local variables
    real(dp) :: u(3, 2, 2), n(3, 2), x(3), h(2)
    integer :: m, a, b

    ! Unit sides u (:, side, triangle) from the vertex, unit normals n.
    do m = 1, 2
      u(:, m, 1) = pt(:, mod(i + m - 1, 3) + 1) - pt(:, i)
      u(:, m, 2) = ps(:, mod(j + m - 1, 3) + 1) - ps(:, j)
    end do
    h = [tri_diam(pt), tri_diam(ps)]
    do m = 1, 2
      n(:, m) = cross3(u(:, 1, m), u(:, 2, m))
      h(m) = norm2(n(:, m))/h(m)**2
      n(:, m) = n(:, m)/norm2(n(:, m))
      do a = 1, 2
        u(:, a, m) = u(:, a, m)/norm2(u(:, a, m))
      end do
    end do
    sharp_vertex = minval(h).lt.sharp_h .or. &
         maxval(matmul(transpose(u(:, :, 1)), u(:, :, 2))).gt.sharp_cos
    if (sharp_vertex) return
    do m = 1, 2
      b = 3 - m
      do a = 1, 2
        x = u(:, a, m) - dot_product(u(:, a, m), n(:, b))*n(:, b)
        if (dot_product(cross3(u(:, 1, b), x), n(:, b)).lt.0) cycle
        if (dot_product(cross3(x, u(:, 2, b)), n(:, b)).lt.0) cycle
        sharp_vertex = sharp_vertex .or. norm2(x).gt.sharp_cos
      end do
    end do

! Finished
    return
  end function sharp_vertex


!=========================================================================================
! Fast preset (order -1; sec:fast, tab:fast): one order for the pair.  D: centroid
! distance; L: larger tri_radius; lambda = 2 pi/|k| (k = 0: infinite).
!   D < 4L: 6; D < max(10L, 2 lambda): 3; else 2.
! far_degree and touch_order raise it (fast_far, fast_sharp).  |k| (larger diameter) >=
! fast_kd: 0, the frozen orders.

  pure integer function pm_fast_order(pt, ps, k)
    implicit none

! Parameters
    real(dp), intent(in) :: pt(3, 3), ps(3, 3)
    complex(dp), value :: k

! Local variables
    real(dp) :: d, l

    pm_fast_order = 0
    if (abs(k)*max(tri_diam(pt), tri_diam(ps)).ge.fast_kd) return
    d = norm2(sum(pt, 2) - sum(ps, 2))/3
    l = max(tri_radius(pt), tri_radius(ps))
    if (d.lt.4*l) then
      pm_fast_order = 6
    else if (d*abs(k).lt.max(10*l*abs(k), pi4)) then
      pm_fast_order = 3
    else
      pm_fast_order = 2
    end if

! Finished
    return
  end function pm_fast_order

end module pm_orders
