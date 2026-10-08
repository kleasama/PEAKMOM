! Invariance under a change of scale at fixed k diam, to |k| = 2.4e6 and Im k = -4e5, and
! the forward recurrence of the strips at k diam = 97.  The touching pair of these checks
! is vt against itself with its vertices rotated.  Runs the checks named on the command
! line, each from the default options.

program test_scale
! Constants
  use, intrinsic :: iso_c_binding, only: c_double, c_double_complex, c_loc, c_null_ptr
  use pm_kinds, only: dp
! Interfaces
  use pm_api, only: peakmom_opts, peakmom_eval_moments_pair, peakmom_eval_tested_pair
  use test_common, only: vt, check, run_checks

  implicit none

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
    real(c_double), parameter :: vr(9) = [vt(4:9), vt(1:3)]
    real(c_double), parameter :: ve(9) = [vt(4:6), vt(1:3), 0.9_dp, -0.6_dp, -0.4_dp]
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
    select case (name)
    case ('self_rotated_k2e6', 'edge_k2e6')
      ! Triangles of 1e-6 at k diam 2.4: L scales as diam^2, with the same estimate.
      vc = merge(vr, ve, name.eq.'self_rotated_k2e6')
      st = peakmom_eval_tested_pair(vt, vc, 2.4_dp, 0.0_dp, 1, 1, 1, 3, 3, c_null_ptr, &
           c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 1, o, c_loc(zl), &
           c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, est)
      st2 = peakmom_eval_tested_pair(1.0e-6_dp*vt, 1.0e-6_dp*vc, 2.4e6_dp, 0.0_dp, 1, 1, &
           1, 3, 3, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, &
           c_null_ptr, 1, o, c_loc(zl2), c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, &
           c_null_ptr, eb)
      call check(st.eq.0 .and. st2.eq.0 .and. abs(est - eb).le.1.0e-3_dp*est .and. &
           maxval(abs(zl - 1.0e12_dp*zl2)).le.1.0e-12_dp*maxval(abs(zl)), &
           trim(merge('self pair, vertices rotated,', 'common-edge pair            ', &
           name.eq.'self_rotated_k2e6'))//' at |k| = 2.4e6: the block of the '// &
           'unit-size pair scaled by diam^2')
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
    case ('self_rotated_lossy_k2e6', 'edge_lossy_k2e6')
      ! With Im k = -4e5 the padding lanes of the strips must not overflow into the
      ! estimate.
      vc = merge(vr, ve, name.eq.'self_rotated_lossy_k2e6')
      st = peakmom_eval_moments_pair(vt, vc, 2.0_dp, -0.4_dp, 1, 5, o, c_loc(a), &
           c_null_ptr, c_loc(c), c_null_ptr, est)
      st2 = peakmom_eval_moments_pair(1.0e-6_dp*vt, 1.0e-6_dp*vc, 2.0e6_dp, -4.0e5_dp, &
           1, 5, o, c_loc(a2), c_null_ptr, c_loc(c2), c_null_ptr, eb)
      call check(st.eq.0 .and. st2.eq.0 .and. abs(est - eb).le.1.0e-3_dp*est .and. &
           maxval(abs(a - 1.0e18_dp*a2)).le.1.0e-12_dp*maxval(abs(a)) .and. &
           maxval(abs(c - 1.0e12_dp*c2)).le.1.0e-12_dp*maxval(abs(a)), &
           trim(merge('self pair, vertices rotated,', 'common-edge pair            ', &
           name.eq.'self_rotated_lossy_k2e6'))//' at k = (2 - 0.4i) 1e6: A, C and '// &
           'the estimate of the unit-size pair')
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
      st = peakmom_eval_moments_pair(vt, vr, 80.0_dp, 0.0_dp, 1, 1, o, c_loc(a), &
           c_null_ptr, c_null_ptr, c_null_ptr, est)
      o%fixed_order = 32
      st2 = peakmom_eval_moments_pair(vt, vr, 80.0_dp, 0.0_dp, 1, 1, o, c_loc(a2), &
           c_null_ptr, c_null_ptr, c_null_ptr, eb)
      call check(st.eq.0 .and. st2.eq.0 .and. &
           maxval(abs(a - a2)).le.1.0e-10_dp*maxval(abs(a2)), &
           'self pair, vertices rotated, at k diam = 97: the ladder agrees with order 32')
    case default
      call check(.false., 'unknown check '//name)
    end select

! Finished
    return
  end subroutine one

end program test_scale
