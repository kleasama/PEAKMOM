! Triangle checks, diameter, unit normal; exact distances and closest points between
! points, segments, triangles.  Triangle = vertex columns p(:, 1:3).

module pm_geom
! Constants
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use pm_kinds, only: dp, pm_status_ok, pm_err_nonfinite_input, pm_err_degenerate_triangle

  implicit none

! Private by default.
  private

! Public entities.
  public :: cross3
  public :: dist2
  public :: tri_check
  public :: tri_diam
  public :: tri_radius
  public :: tri_normal
  public :: tri_heights
  public :: tri_dist
  public :: seg_tri_dist
  public :: seg_tri_at
  public :: pt_tri
  public :: pt_tri_at
  public :: pt_seg_at
  public :: seg_seg_at
  public :: seg_hits_at

! Interface definitions
! x y + z, one rounding (C99); ifx 2026.1 ieee_fma rounds x y first.
  interface
    pure real(dp) function fma(x, y, z) bind(c, name='fma')
      import :: dp
      implicit none
      real(dp), value :: x, y, z
    end function fma
  end interface

contains

!=========================================================================================
! a x b.

  pure function cross3(a, b) result(c)
    implicit none

! Parameters
    real(dp), intent(in) :: a(3), b(3)
    real(dp) :: c(3)

    c(1) = a(2)*b(3) - a(3)*b(2)
    c(2) = a(3)*b(1) - a(1)*b(3)
    c(3) = a(1)*b(2) - a(2)*b(1)

! Finished
    return
  end function cross3


!=========================================================================================
! |a - b|^2; no norm2 scaling needed: pair is translated to a vertex of T', coordinates
! of own size.

  pure real(dp) function dist2(a, b)
    implicit none

! Parameters
    real(dp), intent(in) :: a(3), b(3)

    dist2 = (a(1) - b(1))**2 + (a(2) - b(2))**2 + (a(3) - b(3))**2

! Finished
    return
  end function dist2


!=========================================================================================
! Longest edge.

  pure real(dp) function tri_diam(p)
    implicit none

! Parameters
    real(dp), intent(in) :: p(3, 3)

    tri_diam = max(norm2(p(:, 2) - p(:, 1)), norm2(p(:, 3) - p(:, 2)), &
         norm2(p(:, 1) - p(:, 3)))

! Finished
    return
  end function tri_diam


!=========================================================================================
! Radius about centroid.

  pure real(dp) function tri_radius(p)
    implicit none

! Parameters
    real(dp), intent(in) :: p(3, 3)

! Local variables
    real(dp) :: c(3)

    c(1) = (p(1, 1) + p(1, 2) + p(1, 3))/3
    c(2) = (p(2, 1) + p(2, 2) + p(2, 3))/3
    c(3) = (p(3, 1) + p(3, 2) + p(3, 3))/3
    tri_radius = sqrt(max(dist2(p(:, 1), c), dist2(p(:, 2), c), dist2(p(:, 3), c)))

! Finished
    return
  end function tri_radius


!=========================================================================================
! Unit normal along (p2 - p1) x (p3 - p1).

  pure function tri_normal(p) result(n)
    implicit none

! Parameters
    real(dp), intent(in) :: p(3, 3)
    real(dp) :: n(3)

    n = cross3(p(:, 2) - p(:, 1), p(:, 3) - p(:, 1))
    n = n/norm2(n)

! Finished
    return
  end function tri_normal


!=========================================================================================
! Unit normal n of t and heights h of y(:, 1:3) over its plane, in double-double (fma
! products): height eta d is then off by ulps of itself, not of d.

  pure subroutine tri_heights(t, y, n, h)
    implicit none

! Parameters
    real(dp), intent(in) :: t(3, 3), y(3, 3)
    real(dp), intent(out) :: n(3), h(3)

! Local variables
    real(dp) :: u(2, 3), v(2, 3), c(2, 3), s(2)
    integer :: i, j, k

    do i = 1, 3
      u(:, i) = two_sum(t(i, 2), -t(i, 1))
      v(:, i) = two_sum(t(i, 3), -t(i, 1))
    end do
    do i = 1, 3
      j = mod(i, 3) + 1
      k = mod(j, 3) + 1
      c(:, i) = dd_add(dd_mul(u(:, j), v(:, k)), -dd_mul(u(:, k), v(:, j)))
    end do
    n = c(1, :)/norm2(c(1, :))
    do j = 1, 3
      s = 0
      do i = 1, 3
        s = dd_add(s, dd_mul(c(:, i), two_sum(y(i, j), -t(i, 1))))
      end do
      h(j) = (s(1) + s(2))/norm2(c(1, :))
    end do

! Finished
    return
  end subroutine tri_heights


!=========================================================================================
! s(1) + s(2) = a + b exactly.

  pure function two_sum(a, b) result(s)
    implicit none

! Parameters
    real(dp), value :: a, b
    real(dp) :: s(2)

! Local variables
    real(dp) :: z

    s(1) = a + b
    z = s(1) - a
    s(2) = (a - (s(1) - z)) + (b - z)

! Finished
    return
  end function two_sum


!=========================================================================================
! Double-double product and sum of x and y, to a few u^2.

  pure function dd_mul(x, y) result(p)
    implicit none

! Parameters
    real(dp), intent(in) :: x(2), y(2)
    real(dp) :: p(2)

    p(1) = x(1)*y(1)
    p(2) = fma(x(1), y(1), -p(1)) + (x(1)*y(2) + x(2)*y(1))

! Finished
    return
  end function dd_mul

  pure function dd_add(x, y) result(s)
    implicit none

! Parameters
    real(dp), intent(in) :: x(2), y(2)
    real(dp) :: s(2)

    s = two_sum(x(1), y(1))
    s(2) = s(2) + (x(2) + y(2))

! Finished
    return
  end function dd_add


!=========================================================================================
! Status, diameter d, conditioning cond = d^2/2A.  Bad: non-finite vertices or
! 2A <= 1e-12 d^2.

  pure subroutine tri_check(p, d, cond, status)
    implicit none

! Parameters
    real(dp), intent(in) :: p(3, 3)
    real(dp), intent(out) :: d, cond
    integer, intent(out) :: status

! Local variables
    real(dp) :: a2

    d = 0
    cond = 0
    status = pm_err_nonfinite_input
    if (.not.all(ieee_is_finite(p))) return
    status = pm_err_degenerate_triangle
    d = tri_diam(p)
    if (.not.(d.gt.0.0_dp)) return
    a2 = norm2(cross3(p(:, 2) - p(:, 1), p(:, 3) - p(:, 1)))
    if (a2.le.1.0e-12_dp*d*d) return
    cond = d*d/a2
    status = pm_status_ok

! Finished
    return
  end subroutine tri_check


!=========================================================================================
! Distance between closed triangles, 0 if they touch: min of vertex heights with
! projection inside the other triangle and nine edge distances; 0 if an edge pierces
! the other face.

  pure function tri_dist(a, b) result(d)
    implicit none

! Parameters
    real(dp), intent(in) :: a(3, 3), b(3, 3)
    real(dp) :: d

! Local variables
    real(dp) :: na(3), nb(3), ha(3), hb(3), s, t, e
    integer :: i, j

    na = tri_normal(a)
    nb = tri_normal(b)
    do i = 1, 3
      ha(i) = dot_product(a(:, i) - b(:, 1), nb)
      hb(i) = dot_product(b(:, i) - a(:, 1), na)
    end do
    d = huge(1.0_dp)
    do i = 1, 3
      if (inside(b, nb, a(:, i) - ha(i)*nb)) d = min(d, abs(ha(i)))
      if (inside(a, na, b(:, i) - hb(i)*na)) d = min(d, abs(hb(i)))
      do j = 1, 3
        call seg_seg_at(a(:, i), a(:, mod(i, 3) + 1), b(:, j), b(:, mod(j, 3) + 1), &
             s, t, e)
        d = min(d, e)
      end do
      j = mod(i, 3) + 1
      if (ha(i)*ha(j).lt.0.0_dp) then
        if (inside(b, nb, a(:, i) + ha(i)/(ha(i) - ha(j))*(a(:, j) - a(:, i)))) d = 0
      end if
      if (hb(i)*hb(j).lt.0.0_dp) then
        if (inside(a, na, b(:, i) + hb(i)/(hb(i) - hb(j))*(b(:, j) - b(:, i)))) d = 0
      end if
    end do

! Finished
    return
  end function tri_dist


!=========================================================================================
! Distance, segment ab to closed triangle t.

  pure function seg_tri_dist(a, b, t) result(d)
    implicit none

! Parameters
    real(dp), intent(in) :: a(3), b(3), t(3, 3)
    real(dp) :: d

! Local variables
    real(dp) :: xc(3)

    call seg_tri_at(a, b, t, xc, d)

! Finished
    return
  end function seg_tri_dist


!=========================================================================================
! Distance d, segment ab to closed triangle t; closest point xc of t.

  pure subroutine seg_tri_at(a, b, t, xc, d)
    implicit none

! Parameters
    real(dp), intent(in) :: a(3), b(3), t(3, 3)
    real(dp), intent(out) :: xc(3), d

! Local variables
    real(dp) :: y(3), dj, s, u
    integer :: j
    logical :: hit

    call pt_tri_at(a, t, xc, d)
    call pt_tri_at(b, t, y, dj)
    if (dj.lt.d) then
      d = dj
      xc = y
    end if
    do j = 1, 3
      call seg_seg_at(a, b, t(:, j), t(:, mod(j, 3) + 1), s, u, dj)
      if (dj.lt.d) then
        d = dj
        xc = t(:, j) + u*(t(:, mod(j, 3) + 1) - t(:, j))
      end if
    end do
    call seg_hits_at(a, b, t, y, hit)
    if (hit) then
      d = 0.0_dp
      xc = y
    end if

! Finished
    return
  end subroutine seg_tri_at


!=========================================================================================
! Distance, point x to closed triangle t.

  pure function pt_tri(x, t) result(d)
    implicit none

! Parameters
    real(dp), intent(in) :: x(3), t(3, 3)
    real(dp) :: d

! Local variables
    real(dp) :: xc(3)

    call pt_tri_at(x, t, xc, d)

! Finished
    return
  end function pt_tri


!=========================================================================================
! Distance d, point x to closed triangle t; closest point xc of t.

  pure subroutine pt_tri_at(x, t, xc, d)
    implicit none

! Parameters
    real(dp), intent(in) :: x(3), t(3, 3)
    real(dp), intent(out) :: xc(3), d

! Local variables
    real(dp) :: n(3), y(3), z(3), dj
    integer :: j

    n = tri_normal(t)
    y = x - dot_product(x - t(:, 1), n)*n
    if (inside(t, n, y)) then
      d = abs(dot_product(x - t(:, 1), n))
      xc = y
    else
      d = huge(1.0_dp)
      do j = 1, 3
        call pt_seg_at(x, t(:, j), t(:, mod(j, 3) + 1), z, dj)
        if (dj.lt.d) then
          d = dj
          xc = z
        end if
      end do
    end if

! Finished
    return
  end subroutine pt_tri_at


!=========================================================================================
! Distance d, point x to segment ab; closest point xc of ab.

  pure subroutine pt_seg_at(x, a, b, xc, d)
    implicit none

! Parameters
    real(dp), intent(in) :: x(3), a(3), b(3)
    real(dp), intent(out) :: xc(3), d

! Local variables
    real(dp) :: s, u(3)

    u = b - a
    s = max(0.0_dp, min(1.0_dp, dot_product(x - a, u)/dot_product(u, u)))
    xc = a + s*u
    d = sqrt(dist2(x, xc))

! Finished
    return
  end subroutine pt_seg_at


!=========================================================================================
! Distance d between segments p1 q1, p2 q2; closest-point parameters s, t.

  pure subroutine seg_seg_at(p1, q1, p2, q2, s, t, d)
    implicit none

! Parameters
    real(dp), intent(in) :: p1(3), q1(3), p2(3), q2(3)
    real(dp), intent(out) :: s, t, d

! Local variables
    real(dp) :: d1(3), d2(3), r(3), a, e, f, c, b, den

    d1 = q1 - p1
    d2 = q2 - p2
    r = p1 - p2
    a = dot_product(d1, d1)
    e = dot_product(d2, d2)
    f = dot_product(d2, r)
    c = dot_product(d1, r)
    b = dot_product(d1, d2)
    den = a*e - b*b
    s = 0.0_dp
    if (den.gt.1.0e-14_dp*a*e) s = max(0.0_dp, min(1.0_dp, (b*f - c*e)/den))
    t = (b*s + f)/e
    if (t.lt.0.0_dp) then
      t = 0.0_dp
      s = max(0.0_dp, min(1.0_dp, -c/a))
    else if (t.gt.1.0_dp) then
      t = 1.0_dp
      s = max(0.0_dp, min(1.0_dp, (b - c)/a))
    end if
    d = sqrt((p1(1) + s*d1(1) - p2(1) - t*d2(1))**2 + (p1(2) + s*d1(2) - p2(2) - &
         t*d2(2))**2 + (p1(3) + s*d1(3) - p2(3) - t*d2(3))**2)

! Finished
    return
  end subroutine seg_seg_at


!=========================================================================================
! hit: segment ab strictly crosses the plane of t and pierces t at xc.

  pure subroutine seg_hits_at(a, b, t, xc, hit)
    implicit none

! Parameters
    real(dp), intent(in) :: a(3), b(3), t(3, 3)
    real(dp), intent(out) :: xc(3)
    logical, intent(out) :: hit

! Local variables
    real(dp) :: n(3), da, db

    n = tri_normal(t)
    da = dot_product(a - t(:, 1), n)
    db = dot_product(b - t(:, 1), n)
    hit = .false.
    xc = a
    if (da*db.ge.0.0_dp) return
    xc = a + da/(da - db)*(b - a)
    hit = inside(t, n, xc)

! Finished
    return
  end subroutine seg_hits_at


!=========================================================================================
! True if y (in plane of t, unit normal n) is in closed triangle t.

  pure logical function inside(t, n, y)
    implicit none

! Parameters
    real(dp), intent(in) :: t(3, 3), n(3), y(3)

! Local variables
    integer :: l

    inside = .false.
    do l = 1, 3
      if (dot_product(cross3(t(:, mod(l, 3) + 1) - t(:, l), y - t(:, l)), n) &
           .lt.0.0_dp) return
    end do
    inside = .true.

! Finished
    return
  end function inside

end module pm_geom
