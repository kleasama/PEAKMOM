! Invariance under a change of scale at fixed k diam, to |k| = 2.4e6 and Im k = -4e5, of
! the self pair with its vertices rotated and the common-edge and common-vertex pairs;
! under x -> s (R x + t), k -> k/s, s = 1e-6 and 1e6, of every pair class, the point
! potentials and the plane-wave moments; the forward recurrence of the strips at
! k diam = 97; the right isosceles self pair turned in its plane.  Runs the checks named
! on the command line, each from the default options.

program test_scale
! Constants
  use, intrinsic :: iso_c_binding, only: c_double, c_double_complex, c_loc, c_null_ptr
  use pm_kinds, only: dp
! Interfaces
  use test_shim, only: peakmom_opts, peakmom_eval_moments_pair, &
       peakmom_eval_tested_pair, peakmom_eval_point_moments, peakmom_eval_pw_moments
  use test_common, only: vt, partner, check, run_checks

  implicit none

! Constant definitions
! R a quarter turn about (1, 2, 2)/3 and t of the similarity x -> s (R x + t).
  real(dp), parameter :: rot(3, 3) = reshape([1, 8, -4, -4, 4, 7, 8, 1, 4]/9.0_dp, [3, 3])
  real(dp), parameter :: tr(3) = [5.0_dp, -3.0_dp, 2.0_dp]

  call run_checks(one)

contains

!=========================================================================================
! The check called name, from the options o.

  subroutine one(name, o)
    implicit none

! Parameters
    character(len=*), intent(in) :: name
    type(peakmom_opts), intent(inout) :: o

! Local variables
    character(len=28) :: pair
    real(c_double) :: vj1(9), vc(9), est, eb
    complex(c_double_complex), target :: zl(3, 3), zl2(3, 3), a(3, 3), a2(3, 3), c(3, 3)
    complex(c_double_complex), target :: c2(3, 3)
    integer :: st, st2

    ! The outputs a check compares are filled apart, so that one never written fails it.
    zl = 1
    zl2 = 2
    a = 3
    a2 = 4
    c = 5
    c2 = 6
    pair = merge('self pair, vertices rotated,', 'common-vertex pair          ', &
         name(1:4).eq.'self')
    if (name(1:4).eq.'edge') pair = 'common-edge pair'
    select case (name)
    case ('self_rotated_k2e6', 'edge_k2e6', 'vertex_k2e6')
      ! Triangles of 1e-6 at k diam 2.4: L scales as diam^2, with the same estimate.
      vc = partner(name(1:index(name, '_') - 1))
      st = peakmom_eval_tested_pair(vt, vc, 2.4_dp, 0.0_dp, 1, 1, 1, 3, 3, c_null_ptr, &
           c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 1, o, c_loc(zl), &
           c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, est)
      st2 = peakmom_eval_tested_pair(1.0e-6_dp*vt, 1.0e-6_dp*vc, 2.4e6_dp, 0.0_dp, 1, 1, &
           1, 3, 3, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, &
           c_null_ptr, 1, o, c_loc(zl2), c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, &
           c_null_ptr, eb)
      call check(st.eq.0 .and. st2.eq.0 .and. abs(est - eb).le.1.0e-3_dp*est .and. &
           maxval(abs(zl - 1.0e12_dp*zl2)).le.1.0e-12_dp*maxval(abs(zl)), &
           trim(pair)//' at |k| = 2.4e6: the block of the unit-size pair scaled by '// &
           'diam^2')
    case ('self_k2e6')
      ! The moments scale as diam^3.
      st2 = peakmom_eval_moments_pair(1.0e-6_dp*vt, 1.0e-6_dp*vt, 2.4e6_dp, 0.0_dp, 1, &
           1, o, c_loc(a2), c_null_ptr, c_null_ptr, c_null_ptr, eb)
      st = peakmom_eval_moments_pair(vt, vt, 2.4_dp, 0.0_dp, 1, 1, o, c_loc(a), &
           c_null_ptr, c_null_ptr, c_null_ptr, est)
      call check(st.eq.0 .and. st2.eq.0 .and. &
           maxval(abs(a - 1.0e18_dp*a2)).le.1.0e-12_dp*maxval(abs(a)), &
           'self pair at |k| = 2.4e6: the moments of the pair of unit size scaled by '// &
           'diam^3')
    case ('self_rotated_lossy_k2e6', 'edge_lossy_k2e6', 'vertex_lossy_k2e6')
      ! With Im k = -4e5 the padding lanes of the strips must not overflow into the
      ! estimate.
      vc = partner(name(1:index(name, '_') - 1))
      st = peakmom_eval_moments_pair(vt, vc, 2.0_dp, -0.4_dp, 1, 5, o, c_loc(a), &
           c_null_ptr, c_loc(c), c_null_ptr, est)
      st2 = peakmom_eval_moments_pair(1.0e-6_dp*vt, 1.0e-6_dp*vc, 2.0e6_dp, -4.0e5_dp, &
           1, 5, o, c_loc(a2), c_null_ptr, c_loc(c2), c_null_ptr, eb)
      call check(st.eq.0 .and. st2.eq.0 .and. abs(est - eb).le.1.0e-3_dp*est .and. &
           maxval(abs(a - 1.0e18_dp*a2)).le.1.0e-12_dp*maxval(abs(a)) .and. &
           maxval(abs(c - 1.0e12_dp*c2)).le.1.0e-12_dp*maxval(abs(a)), &
           trim(pair)//' at k = (2 - 0.4i) 1e6: A, C and the estimate of the '// &
           'unit-size pair')
    case ('near_1e3_smaller')
      ! A near pair at 1e-3 of its size (k diam fixed): C grows as 1/diam against A, and
      ! an estimate judging A at the scale of C left the ladder at another rung.
      o%tol = 1.0e-6_dp
      vj1 = [0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.3_dp, 0.8_dp, 0.0_dp]
      vc = vj1 + [0.0_dp, 0.0_dp, 0.1_dp, 0.0_dp, 0.0_dp, 0.1_dp, 0.0_dp, 0.0_dp, 0.1_dp]
      st = peakmom_eval_moments_pair(vj1, vc, 2.4_dp, 0.0_dp, 1, 5, o, c_loc(a), &
           c_null_ptr, c_loc(c), c_null_ptr, est)
      st2 = peakmom_eval_moments_pair(1.0e-3_dp*vj1, 1.0e-3_dp*vc, 2.4e3_dp, 0.0_dp, 1, &
           5, o, c_loc(a2), c_null_ptr, c_loc(c2), c_null_ptr, eb)
      call check(st.eq.0 .and. st2.eq.0 .and. abs(est - eb).le.1.0e-3_dp*est .and. &
           maxval(abs(a - 1.0e9_dp*a2)).le.1.0e-12_dp*maxval(abs(a)) .and. &
           maxval(abs(c - 1.0e6_dp*c2)).le.1.0e-12_dp*maxval(abs(c)), &
           'near pair at 1e-3 of its size: A, C and the estimate of the unit-size pair')
    case ('self_rotated_kd97')
      ! At k diam = 97 the strips take the forward recurrence: the ladder against order
      ! 32.
      vc = partner('self')
      st = peakmom_eval_moments_pair(vt, vc, 80.0_dp, 0.0_dp, 1, 1, o, c_loc(a), &
           c_null_ptr, c_null_ptr, c_null_ptr, est)
      o%fixed_order = 32
      st2 = peakmom_eval_moments_pair(vt, vc, 80.0_dp, 0.0_dp, 1, 1, o, c_loc(a2), &
           c_null_ptr, c_null_ptr, c_null_ptr, eb)
      call check(st.eq.0 .and. st2.eq.0 .and. &
           maxval(abs(a - a2)).le.1.0e-10_dp*maxval(abs(a2)), &
           'self pair, vertices rotated, at k diam = 97: the ladder agrees with order 32')
    case ('similar_self', 'similar_edge', 'similar_vertex', 'similar_far')
      call similar_pair(partner(name(9:)), o, name(9:))
    case ('similar_vertex_on_edge', 'similar_vertex_on_face', 'similar_near')
      call similar_pair(partner(name(9:)), o, name(9:))
    case ('similar_piercing', 'similar_overlap')
      call similar_pair(partner(name(9:)), o, name(9:))
    case ('similar_point')
      call similar_point(o)
    case ('similar_pw')
      call similar_pw(o)
    case ('turned_right_self')
      call turned_right_self(o)
    case default
      call check(.false., 'unknown check '//name)
    end select

! Finished
    return
  end subroutine one


!=========================================================================================
! The right isosceles self pair, whose near tests meet their threshold, turned in its
! plane by 30, 45, 90 and 180 degrees: its blocks L, nL, K and nK within 1e-13 of the
! unturned ones, one rule at every turn, at k = 2 and tol 1e-6 and 1e-8.

  subroutine turned_right_self(o)
    implicit none

! Parameters
    type(peakmom_opts), intent(inout) :: o

! Local variables
    real(dp), parameter :: deg(0:4) = [0.0_dp, 30.0_dp, 45.0_dp, 90.0_dp, 180.0_dp]
    complex(c_double_complex), target :: z(3, 3, 4, 0:4)
    real(c_double), target :: r(3, 3, 2)
    real(c_double) :: x(9), est
    real(dp) :: t
    integer :: st(0:4), it, j

    do it = 1, 2
      o%tol = merge(1.0e-6_dp, 1.0e-8_dp, it.eq.1)
      do j = 0, 4
        t = deg(j)*acos(-1.0_dp)/180
        x = [0.0_dp, 0.0_dp, 0.0_dp, cos(t), sin(t), 0.0_dp, -sin(t), cos(t), 0.0_dp]
        z(:, :, :, j) = j
        st(j) = peakmom_eval_tested_pair(x, x, 2.0_dp, 0.0_dp, 1, 1, 1, 3, 3, &
             c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 15, &
             o, c_loc(z(1, 1, 1, j)), c_loc(z(1, 1, 2, j)), c_loc(z(1, 1, 3, j)), &
             c_loc(z(1, 1, 4, j)), c_loc(r(1, 1, 1)), c_loc(r(1, 1, 2)), est)
      end do
      call check(all(st.eq.0) .and. maxval(abs(z(:, :, :, 1:4) - &
           spread(z(:, :, :, 0), 4, 4))).le.1.0e-13_dp*maxval(abs(z(:, :, :, 0))), &
           'right isosceles self pair turned in its plane, tol '// &
           trim(merge('1e-6', '1e-8', it.eq.1))//': the blocks of the unturned pair')
    end do

! Finished
    return
  end subroutine turned_right_self


!=========================================================================================
! The moments of the pair (vt, vs) at order 2 and its RWG blocks L, nL, K, nK, i4K and
! i4nK under x -> s (R x + t), k -> k/s, at s = 1e-6 and 1e6: A scales as s^3 and the rest
! as s^2, within 10 times the larger of tol and the two estimates, at k = 2 and 2 - 0.4i.

  subroutine similar_pair(vs, o, what)
    implicit none

! Parameters
    real(dp), intent(in) :: vs(9)
    type(peakmom_opts), intent(inout) :: o
    character(len=*), intent(in) :: what

! Local variables
    complex(c_double_complex), target :: a(6, 6, 2), c(6, 6, 2), b(6, 6, 3, 2)
    complex(c_double_complex), target :: d(6, 6, 3, 2), z(3, 3, 4, 2)
    real(c_double), target :: r(3, 3, 2, 2)
    real(c_double) :: xt(9), xs(9), est(2), eb(2)
    real(dp) :: ki, s, f, e, ez
    integer :: st(2), sb(2), ik, is, j

    o%tol = 1.0e-10_dp
    do ik = 1, 2
      ki = merge(0.0_dp, -0.4_dp, ik.eq.1)
      do is = 1, 2
        s = merge(1.0e-6_dp, 1.0e6_dp, is.eq.1)
        ! The pair itself once per k, then its image.
        do j = is, 2
          f = merge(1.0_dp, s, j.eq.1)
          xt = merge(vt, move(vt, s), j.eq.1)
          xs = merge(vs, move(vs, s), j.eq.1)
          a(:, :, j) = j
          b(:, :, :, j) = j
          c(:, :, j) = j
          d(:, :, :, j) = j
          z(:, :, :, j) = j
          r(:, :, :, j) = j
          st(j) = peakmom_eval_moments_pair(xt, xs, 2/f, ki/f, 2, 15, o, &
               c_loc(a(1, 1, j)), c_loc(b(1, 1, 1, j)), c_loc(c(1, 1, j)), &
               c_loc(d(1, 1, 1, j)), est(j))
          sb(j) = peakmom_eval_tested_pair(xt, xs, 2/f, ki/f, 1, 1, 1, 3, 3, c_null_ptr, &
               c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 15, o, &
               c_loc(z(1, 1, 1, j)), c_loc(z(1, 1, 2, j)), c_loc(z(1, 1, 3, j)), &
               c_loc(z(1, 1, 4, j)), c_loc(r(1, 1, 1, j)), c_loc(r(1, 1, 2, j)), eb(j))
        end do
        e = max(maxval(abs(a(:, :, 2)/s**3 - a(:, :, 1))), &
             maxval(abs(b(:, :, :, 2)/s**2 - b(:, :, :, 1))), &
             maxval(abs(c(:, :, 2)/s**2 - c(:, :, 1))), &
             maxval(abs(d(:, :, :, 2)/s**2 - d(:, :, :, 1))))
        ez = max(maxval(abs(z(:, :, :, 2)/s**2 - z(:, :, :, 1))), &
             maxval(abs(r(:, :, :, 2)/s**2 - r(:, :, :, 1))))
        call check(all(st.eq.0) .and. all(sb.eq.0) .and. &
             e.le.10*max(o%tol, maxval(est))*maxval(abs(a(:, :, 1))) .and. &
             ez.le.10*max(o%tol, maxval(eb))*max(maxval(abs(z(:, :, :, 1))), &
             maxval(abs(r(:, :, :, 1)))), 'moments and blocks of the '//what// &
             ' pair under x -> s (R x + t), k -> k/s, s = '// &
             trim(merge('1e-6', '1e6 ', is.eq.1))//', k = '// &
             trim(merge('2       ', '2 - 0.4i', ik.eq.1)))
      end do
    end do

! Finished
    return
  end subroutine similar_pair


!=========================================================================================
! S, S' and grad S of vt at order 2 at a point 0.17 from it and one 2.7 away under
! x -> s (R x + t), k -> k/s, at s = 1e-6 and 1e6: S scales as s, S' holds and grad S
! turns with R, within 10 times the larger of tol and the two estimates, at k = 2 and
! 2 - 0.4i.

  subroutine similar_point(o)
    implicit none

! Parameters
    type(peakmom_opts), intent(inout) :: o

! Local variables
    complex(c_double_complex) :: sv(6, 2, 2), sp(6, 2, 2), gs(3, 6, 2, 2), g(3, 6, 2)
    real(c_double) :: x(3), y(6), est(2)
    real(dp) :: ki, s, f, e
    integer :: st(2), ik, is, j

    o%tol = 1.0e-10_dp
    x = (vt(1:3) + vt(4:6) + vt(7:9))/3
    y = [x + [0.05_dp, 0.1_dp, 0.12_dp], x + [2.0_dp, -1.0_dp, 1.5_dp]]
    do ik = 1, 2
      ki = merge(0.0_dp, -0.4_dp, ik.eq.1)
      do is = 1, 2
        s = merge(1.0e-6_dp, 1.0e6_dp, is.eq.1)
        do j = is, 2
          f = merge(1.0_dp, s, j.eq.1)
          sv(:, :, j) = j
          sp(:, :, j) = j
          gs(:, :, :, j) = j
          st(j) = peakmom_eval_point_moments(merge(vt, move(vt, s), j.eq.1), 2/f, ki/f, &
               2, 2, merge(y, move(y, s), j.eq.1), o, sv(:, :, j), sp(:, :, j), &
               gs(:, :, :, j), est(j))
        end do
        g = reshape(matmul(rot, reshape(gs(:, :, :, 1), [3, 12])), [3, 6, 2])
        e = max(maxval(abs(sv(:, :, 2)/s - sv(:, :, 1)))/maxval(abs(sv(:, :, 1))), &
             maxval(abs(sp(:, :, 2) - sp(:, :, 1)))/maxval(abs(sp(:, :, 1))), &
             maxval(abs(gs(:, :, :, 2) - g))/maxval(abs(g)))
        call check(all(st.eq.0) .and. e.le.10*max(o%tol, maxval(est)), &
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
! u -> R u, k -> k/s, at s = 1e-6 and 1e6: they scale as s^2 with the phase
! e^(ik R u.t), within 10 times the larger of tol and the two estimates, at k = 2 and
! 2 - 0.4i.

  subroutine similar_pw(o)
    implicit none

! Parameters
    type(peakmom_opts), intent(inout) :: o

! Local variables
    complex(c_double_complex) :: pw(6, 2, 2), ph(6, 2)
    real(c_double) :: u(3, 2), est(2)
    real(dp) :: ki, s, f, e
    integer :: st(2), ik, is, j

    o%tol = 1.0e-10_dp
    u = reshape([0.36_dp, 0.48_dp, 0.8_dp, 0.6_dp, 0.0_dp, -0.8_dp], [3, 2])
    do ik = 1, 2
      ki = merge(0.0_dp, -0.4_dp, ik.eq.1)
      ph = spread(exp((0, 1)*cmplx(2, ki, dp)*matmul(tr, matmul(rot, u))), 1, 6)
      do is = 1, 2
        s = merge(1.0e-6_dp, 1.0e6_dp, is.eq.1)
        do j = is, 2
          f = merge(1.0_dp, s, j.eq.1)
          pw(:, :, j) = j
          st(j) = peakmom_eval_pw_moments(merge(vt, move(vt, s), j.eq.1), 2/f, ki/f, 2, &
               2, merge(u, matmul(rot, u), j.eq.1), o, pw(:, :, j), est(j))
        end do
        e = maxval(abs(pw(:, :, 2)/s**2 - ph*pw(:, :, 1)))/maxval(abs(ph*pw(:, :, 1)))
        call check(all(st.eq.0) .and. e.le.10*max(o%tol, maxval(est)), &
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
