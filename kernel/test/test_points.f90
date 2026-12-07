! Point potentials: lossy decay far away, the principal value on the surface and the
! honesty of the estimate.  Runs the checks named on the command line, each from the
! default options.

program test_points
! Constants
  use, intrinsic :: iso_c_binding, only: c_double, c_double_complex
  use pm_kinds, only: dp
! Interfaces
  use test_shim, only: peakmom_opts, peakmom_eval_point_moments
  use test_common, only: vt, unit, check, run_checks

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
    real(c_double) :: x(3), est
    complex(c_double_complex) :: s1(10, 1), sp1(10, 1), gs1(3, 10, 1)
    complex(c_double_complex) :: s2(10, 1), sp2(10, 1), gs2(3, 10, 1)
    integer :: st, st2

    select case (name)
    case ('lossy_far_vanish')
      x = [1.0_dp/3, 1.0_dp/3, 720.0_dp]
      s1 = 1
      st = peakmom_eval_point_moments(unit, 1.0_dp, 1.0_dp, 1, 1, x, o, s1, sp1, gs1, est)
      call check(st.eq.0 .and. maxval(abs(s1(1:3, 1))).le.1.0e-300_dp, &
           'lossy potentials far away vanish instead of overflowing')
    case ('centroid_principal_value')
      ! The centroid of a tilted triangle of 1e-6 at a 3 m offset is on it to the rounding
      ! of its own coordinates: the principal value (S' = 0), not a one-sided limit of
      ! random sign.
      x = (vt(1:3) + vt(4:6) + vt(7:9))/3*1.0e-6_dp + 3.0_dp
      sp1 = 1
      st = peakmom_eval_point_moments(1.0e-6_dp*vt + 3.0_dp, 1.0e6_dp, 0.0_dp, 1, 1, x, &
           o, s1, sp1, gs1, est)
      call check((st.eq.0 .or. st.eq.5) .and. maxval(abs(sp1(1:3, 1))).le.0 .and. &
           all(abs(gs1(:, 1:3, 1)).lt.huge(1.0_dp)), &
           'centroid of a 1e-6 triangle at a 3 m offset: principal value')
    case ('status_ok_within_10tol')
      ! A far point where successive orders pick the same direct rule.
      x = [2.3559_dp, -6.4087_dp, 0.6742_dp]
      st = peakmom_eval_point_moments(unit, 1.0_dp, 0.0_dp, 3, 1, x, o, s1, sp1, gs1, est)
      o%tol = 1.0e-13_dp
      st2 = peakmom_eval_point_moments(unit, 1.0_dp, 0.0_dp, 3, 1, x, o, s2, sp2, gs2, &
           est)
      call check(st2.eq.0 .and. (st.eq.5 .or. sum(abs(s1 - s2)) + sum(abs(sp1 - sp2)) + &
           sum(abs(gs1 - gs2)).le.1.0e-7_dp*(sum(abs(s2)) + sum(abs(sp2)) + &
           sum(abs(gs2)))), 'status ok point potentials within 10 tol')
    case default
      call check(.false., 'unknown check '//name)
    end select

! Finished
    return
  end subroutine one

end program test_points
