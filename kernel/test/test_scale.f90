! Invariance under a change of scale at fixed k diam, to |k| = 2.4e6 and Im k = -4e5, of
! the self pair with its vertices rotated and the common-edge and common-vertex pairs;
! under x -> s (R x + t), k -> k/s, s = 1e-6 and 1e6, of every pair class, the point
! potentials and the plane-wave moments; the strips at k diam = 97 against order 32; the
! right isosceles self pair turned in its plane.  Runs the checks named on the command
! line.

program test_scale
! Constants
  use, intrinsic :: iso_c_binding, only: c_double_complex
  use pm_kinds, only: dp
! Interfaces
  use pm_moments, only: pm_mom_point, pm_mom_pw
  use test_common, only: vt, partner, tri, rel, check, blocks, moments, opts, run_checks

  implicit none

! Constant definitions
! R a quarter turn about (1, 2, 2)/3 and t of the similarity x -> s (R x + t).
  real(dp), parameter :: rot(3, 3) = reshape([1, 8, -4, -4, 4, 7, 8, 1, 4]/9.0_dp, [3, 3])
  real(dp), parameter :: tr(3) = [5.0_dp, -3.0_dp, 2.0_dp]
! Rounding bound of a scaled result: the same rules run on both.
  real(dp), parameter :: ulp = 1.0e-11_dp
! Target of the default orders.
  real(dp), parameter :: bound = 1.0e-6_dp

  call run_checks(one)

contains

!=========================================================================================
! The check called name.

  subroutine one(name)
    implicit none

! Parameters
    character(len=*), intent(in) :: name

! Local variables
    character(len=28) :: pair
    real(dp) :: vj1(9), vc(9)
    complex(dp) :: x(10, 10, 8), y(10, 10, 8)
    complex(c_double_complex) :: z(3, 3, 4), z2(3, 3, 4)
    real(dp) :: r(3, 3, 2)
    integer :: st, st2

    ! The outputs a check compares are filled apart, so that one never written fails it.
    x = 1
    y = 2
    z = 3
    z2 = 4
    pair = merge('self pair, vertices rotated,', 'common-vertex pair          ', &
         name(1:4).eq.'self')
    if (name(1:4).eq.'edge') pair = 'common-edge pair'
    select case (name)
    case ('self_rotated_k2e6', 'edge_k2e6', 'vertex_k2e6')
      ! Triangles of 1e-6 at k diam 2.4: L scales as diam^2.
      vc = partner(name(1:index(name, '_') - 1))
      st = blocks(vt, vc, (2.4_dp, 0.0_dp), 1, 1, 1, 0, z, r)
      st2 = blocks(1.0e-6_dp*vt, 1.0e-6_dp*vc, (2.4e6_dp, 0.0_dp), 1, 1, 1, 0, z2, r)
      call check(st.eq.0 .and. st2.eq.0 .and. maxval(abs(z(:, :, 1) - &
           1.0e12_dp*z2(:, :, 1))).le.ulp*maxval(abs(z(:, :, 1))), &
           trim(pair)//' at |k| = 2.4e6: the block of the unit-size pair scaled by '// &
           'diam^2')
    case ('self_k2e6')
      ! The moments scale as diam^3.
      call moments(1.0e-6_dp*vt, 1.0e-6_dp*vt, 1, (2.4e6_dp, 0.0_dp), 1, 0, y, st2)
      call moments(vt, vt, 1, (2.4_dp, 0.0_dp), 1, 0, x, st)
      call check(st.eq.0 .and. st2.eq.0 .and. &
           maxval(abs(x(1:3, 1:3, 1) - 1.0e18_dp*y(1:3, 1:3, 1))).le. &
           ulp*maxval(abs(x(1:3, 1:3, 1))), &
           'self pair at |k| = 2.4e6: the moments of the pair of unit size scaled by '// &
           'diam^3')
    case ('self_rotated_lossy_k2e6', 'edge_lossy_k2e6', 'vertex_lossy_k2e6')
      ! With Im k = -4e5 the padding lanes of the strips must not overflow.
      vc = partner(name(1:index(name, '_') - 1))
      call moments(vt, vc, 1, (2.0_dp, -0.4_dp), 5, 0, x, st)
      call moments(1.0e-6_dp*vt, 1.0e-6_dp*vc, 1, (2.0e6_dp, -4.0e5_dp), 5, 0, y, st2)
      call check(st.eq.0 .and. st2.eq.0 .and. &
           maxval(abs(x(1:3, 1:3, 1) - 1.0e18_dp*y(1:3, 1:3, 1))).le. &
           ulp*maxval(abs(x(1:3, 1:3, 1))) .and. &
           maxval(abs(x(1:3, 1:3, 5) - 1.0e12_dp*y(1:3, 1:3, 5))).le. &
           ulp*maxval(abs(x(1:3, 1:3, 1))), &
           trim(pair)//' at k = (2 - 0.4i) 1e6: A and C of the unit-size pair')
    case ('near_1e3_smaller')
      ! A near pair at 1e-3 of its size (k diam fixed): C grows as 1/diam against A.
      vj1 = [0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.3_dp, 0.8_dp, 0.0_dp]
      vc = vj1 + [0.0_dp, 0.0_dp, 0.1_dp, 0.0_dp, 0.0_dp, 0.1_dp, 0.0_dp, 0.0_dp, 0.1_dp]
      call moments(vj1, vc, 1, (2.4_dp, 0.0_dp), 5, 0, x, st)
      call moments(1.0e-3_dp*vj1, 1.0e-3_dp*vc, 1, (2.4e3_dp, 0.0_dp), 5, 0, y, st2)
      call check(st.eq.0 .and. st2.eq.0 .and. &
           maxval(abs(x(1:3, 1:3, 1) - 1.0e9_dp*y(1:3, 1:3, 1))).le. &
           ulp*maxval(abs(x(1:3, 1:3, 1))) .and. &
           maxval(abs(x(1:3, 1:3, 5) - 1.0e6_dp*y(1:3, 1:3, 5))).le. &
           ulp*maxval(abs(x(1:3, 1:3, 5))), &
           'near pair at 1e-3 of its size: A and C of the unit-size pair')
    case ('self_rotated_kd97')
      ! At k diam = 97 the strips take the forward recurrence: the default orders against
      ! order 32.
      vc = partner('self')
      call moments(vt, vc, 1, (80.0_dp, 0.0_dp), 1, 0, x, st)
      call moments(vt, vc, 1, (80.0_dp, 0.0_dp), 1, 32, y, st2)
      call check(st.eq.0 .and. st2.eq.0 .and. &
           rel([x(1:3, 1:3, 1)], [y(1:3, 1:3, 1)]).le.bound, &
           'self pair, vertices rotated, at k diam = 97: the default orders agree '// &
           'with order 32')
    case ('similar_self', 'similar_edge', 'similar_vertex', 'similar_far')
      call similar_pair(partner(name(9:)), name(9:))
    case ('similar_vertex_on_edge', 'similar_vertex_on_face', 'similar_near')
      call similar_pair(partner(name(9:)), name(9:))
    case ('similar_piercing', 'similar_overlap')
      call similar_pair(partner(name(9:)), name(9:))
    case ('similar_point')
      call similar_point()
    case ('similar_pw')
      call similar_pw()
    case ('turned_right_self')
      call turned_right_self()
    case default
      call check(.false., 'unknown check '//name)
    end select

! Finished
    return
  end subroutine one


!=========================================================================================
! The right isosceles self pair turned in its plane by 30, 45, 90 and 180 degrees: its
! blocks L, nL, K and nK within 1e-13 of the unturned ones (one rule at every turn), at
! k = 2.

  subroutine turned_right_self()
    implicit none

! Local variables
    real(dp), parameter :: deg(0:4) = [0.0_dp, 30.0_dp, 45.0_dp, 90.0_dp, 180.0_dp]
    complex(c_double_complex) :: z(3, 3, 4, 0:4)
    real(dp) :: r(3, 3, 2), x(9), t
    integer :: st(0:4), j

    do j = 0, 4
      t = deg(j)*acos(-1.0_dp)/180
      x = [0.0_dp, 0.0_dp, 0.0_dp, cos(t), sin(t), 0.0_dp, -sin(t), cos(t), 0.0_dp]
      z(:, :, :, j) = j
      st(j) = blocks(x, x, (2.0_dp, 0.0_dp), 1, 1, 15, 0, z(:, :, :, j), r)
    end do
    call check(all(st.eq.0) .and. maxval(abs(z(:, :, :, 1:4) - &
         spread(z(:, :, :, 0), 4, 4))).le.1.0e-13_dp*maxval(abs(z(:, :, :, 0))), &
         'right isosceles self pair turned in its plane: the blocks of the unturned pair')

! Finished
    return
  end subroutine turned_right_self


!=========================================================================================
! The moments of the pair (vt, vs) at order 2 and its RWG blocks L, nL, K, nK, i4K and
! i4nK under x -> s (R x + t), k -> k/s, at s = 1e-6 and 1e6: A scales as s^3 and the rest
! as s^2, within ulp of the scale (moments of the clipped overlap: 10 ulp, 3.2e-11 with
! FMA at s = 1e6), at k = 2 and 2 - 0.4i.

  subroutine similar_pair(vs, what)
    implicit none

! Parameters
    real(dp), intent(in) :: vs(9)
    character(len=*), intent(in) :: what

! Local variables
    complex(dp) :: x(10, 10, 8, 2), k
    complex(c_double_complex) :: z(3, 3, 4, 2)
    real(dp) :: r(3, 3, 2, 2), xt(9), xs(9), s, f, e, ez, tm
    integer :: st(2), sb(2), ik, is, j, l, sc(8)

    sc = [3, 2, 2, 2, 2, 2, 2, 2]
    tm = merge(10*ulp, ulp, what.eq.'overlap')
    do ik = 1, 2
      do is = 1, 2
        s = merge(1.0e-6_dp, 1.0e6_dp, is.eq.1)
        ! The pair itself once per k, then its image.
        do j = 1, 2
          f = merge(1.0_dp, s, j.eq.1)
          k = cmplx(2.0_dp, merge(0.0_dp, -0.4_dp, ik.eq.1), dp)/f
          xt = merge(vt, move(vt, s), j.eq.1)
          xs = merge(vs, move(vs, s), j.eq.1)
          x(:, :, :, j) = j
          z(:, :, :, j) = j
          r(:, :, :, j) = j
          call moments(xt, xs, 2, k, 15, 0, x(:, :, :, j), st(j))
          sb(j) = blocks(xt, xs, k, 1, 1, 15, 0, z(:, :, :, j), r(:, :, :, j))
        end do
        e = 0
        do l = 1, 8
          e = max(e, maxval(abs(x(1:6, 1:6, l, 2)/s**sc(l) - x(1:6, 1:6, l, 1))))
        end do
        ez = max(maxval(abs(z(:, :, :, 2)/s**2 - z(:, :, :, 1))), &
             maxval(abs(r(:, :, :, 2)/s**2 - r(:, :, :, 1))))
        call check(all(st.eq.0) .and. all(sb.eq.0) .and. &
             e.le.tm*maxval(abs(x(1:6, 1:6, 1, 1))) .and. &
             ez.le.ulp*max(maxval(abs(z(:, :, :, 1))), maxval(abs(r(:, :, :, 1)))), &
             'moments and blocks of the '//what//' pair under x -> s (R x + t), k -> '// &
             'k/s, s = '//trim(merge('1e-6', '1e6 ', is.eq.1))//', k = '// &
             trim(merge('2       ', '2 - 0.4i', ik.eq.1)))
      end do
    end do

! Finished
    return
  end subroutine similar_pair


!=========================================================================================
! S, S' and grad S of vt at order 2 at a point 0.17 from it and one 2.7 away under
! x -> s (R x + t), k -> k/s, at s = 1e-6 and 1e6: S scales as s, S' holds and grad S
! turns with R, within ulp of the scale, at k = 2 and 2 - 0.4i.

  subroutine similar_point()
    implicit none

! Local variables
    complex(dp) :: sv(6, 2, 2), sp(6, 2, 2), gs(3, 6, 2, 2), g(3, 6, 2), k
    real(dp) :: x(3), y(3, 2), s, f, e
    integer :: st(2), ik, is, j

    x = (vt(1:3) + vt(4:6) + vt(7:9))/3
    y(:, 1) = x + [0.05_dp, 0.1_dp, 0.12_dp]
    y(:, 2) = x + [2.0_dp, -1.0_dp, 1.5_dp]
    do ik = 1, 2
      do is = 1, 2
        s = merge(1.0e-6_dp, 1.0e6_dp, is.eq.1)
        do j = 1, 2
          f = merge(1.0_dp, s, j.eq.1)
          k = cmplx(2.0_dp, merge(0.0_dp, -0.4_dp, ik.eq.1), dp)/f
          sv(:, :, j) = j
          sp(:, :, j) = j
          gs(:, :, :, j) = j
          call pm_mom_point(tri(merge(vt, move(vt, s), j.eq.1)), 2, k, &
               reshape(merge(y, reshape(move(reshape(y, [6]), s), [3, 2]), j.eq.1), &
               [3, 2]), opts(0), sv(:, :, j), sp(:, :, j), gs(:, :, :, j), st(j))
        end do
        g = reshape(matmul(rot, reshape(gs(:, :, :, 1), [3, 12])), [3, 6, 2])
        e = max(rel([sv(:, :, 2)/s], [sv(:, :, 1)]), rel([sp(:, :, 2)], [sp(:, :, 1)]), &
             rel([gs(:, :, :, 2)], [g]))
        call check(all(st.eq.0) .and. e.le.ulp, &
             'point potentials under x -> s (R x + t), k -> k/s, s = '// &
             trim(merge('1e-6', '1e6 ', is.eq.1))//', k = '// &
             trim(merge('2       ', '2 - 0.4i', ik.eq.1)))
      end do
    end do

! Finished
    return
  end subroutine similar_point


!=========================================================================================
! The plane-wave moments of vt at order 2 for two directions u under x -> s (R x + t),
! u -> R u, k -> k/s, at s = 1e-6 and 1e6: they scale as s^2 with the phase e^(ik R u.t),
! within ulp, at k = 2 and 2 - 0.4i.

  subroutine similar_pw()
    implicit none

! Local variables
    complex(dp) :: pw(6, 2, 2), ph(6, 2), k
    real(dp) :: u(3, 2), s, f, e
    integer :: st(2), ik, is, j

    u = reshape([0.36_dp, 0.48_dp, 0.8_dp, 0.6_dp, 0.0_dp, -0.8_dp], [3, 2])
    do ik = 1, 2
      k = cmplx(2.0_dp, merge(0.0_dp, -0.4_dp, ik.eq.1), dp)
      ph = spread(exp((0, 1)*k*matmul(tr, matmul(rot, u))), 1, 6)
      do is = 1, 2
        s = merge(1.0e-6_dp, 1.0e6_dp, is.eq.1)
        do j = 1, 2
          f = merge(1.0_dp, s, j.eq.1)
          pw(:, :, j) = j
          call pm_mom_pw(tri(merge(vt, move(vt, s), j.eq.1)), 2, k/f, &
               merge(u, matmul(rot, u), j.eq.1), opts(0), pw(:, :, j), st(j))
        end do
        e = rel([pw(:, :, 2)/s**2], [ph*pw(:, :, 1)])
        call check(all(st.eq.0) .and. e.le.ulp, &
             'plane-wave moments under x -> s (R x + t), k -> k/s, s = '// &
             trim(merge('1e-6', '1e6 ', is.eq.1))//', k = '// &
             trim(merge('2       ', '2 - 0.4i', ik.eq.1)))
      end do
    end do

! Finished
    return
  end subroutine similar_pw


!=========================================================================================
! The points v, three coordinates each, under x -> s (R x + t).

  pure function move(v, s) result(w)
    implicit none

! Parameters
    real(dp), intent(in) :: v(:), s
    real(dp) :: w(size(v))

! Local variables
    integer :: n

    n = size(v)/3
    w = s*reshape(matmul(rot, reshape(v, [3, n])) + spread(tr, 2, n), [3*n])

! Finished
    return
  end function move

end program test_scale
