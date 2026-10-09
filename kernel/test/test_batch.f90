! Batched, gridded, symmetric and threaded calls against single and serial calls.  Runs
! the checks named on the command line, each from the default options.

program test_batch
! Constants
  use, intrinsic :: iso_c_binding, only: c_double, c_double_complex, c_int, c_loc, &
       c_null_ptr
  use pm_kinds, only: dp
! Interfaces
  use pm_api, only: peakmom_opts, peakmom_eval_point_moments, &
       peakmom_eval_pw_moments, peakmom_eval_tested_pair, peakmom_eval_tested_pairs, &
       peakmom_eval_tested_blocks
  use test_common, only: vt, cap, k, check, run_checks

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
    real(c_double), target :: r4g(3, 3, 4, 4), r4h(3, 3, 4, 4)
    real(c_double) :: vbt(9, 64), vbs(9, 64), vp(9, 32), pts(3, 16), dirs(3, 130), eb(64)
    real(c_double) :: eg(16), est
    complex(c_double_complex), target :: a(3, 3), zb(3, 3, 64), zb2(3, 3, 64)
    complex(c_double_complex), target :: zh(3, 3, 16)
    complex(c_double_complex), target :: zg(3, 3, 4, 4), zg2(3, 3, 4, 4)
    complex(c_double_complex) :: s3(3, 16), sp3(3, 16), gs3(3, 3, 16), s4(3, 16)
    complex(c_double_complex) :: sp4(3, 16), gs4(3, 3, 16), pw1(3, 130), pw2(3, 130)
    integer(c_int) :: stb(64), stg(16)
    integer :: st, st2, i
    logical :: ok

    ! 64 shifted copies of vt, every ninth replaced by vt with rotated vertices; 16 points
    ! and 130 directions.
    do i = 1, 64
      vbt(:, i) = vt
      vbs(:, i) = vt + reshape(spread([1.2_dp + 0.05_dp*i, 0.3_dp, -0.2_dp], 2, 3), [9])
      if (modulo(i, 9).eq.0) vbs(:, i) = [vt(4:9), vt(1:3)]
    end do
    do i = 1, 16
      pts(:, i) = [0.3_dp + 0.1_dp*i, 0.2_dp - 0.05_dp*i, 0.02_dp*i]
    end do
    do i = 1, 130
      dirs(:, i) = [cos(0.05_dp*i), sin(0.05_dp*i)*cos(0.3_dp*i), &
           sin(0.05_dp*i)*sin(0.3_dp*i)]
    end do
    ! The outputs a check compares are filled apart, so that one never written fails it.
    zb = 1
    zb2 = 2
    zh = 3
    zg = 4
    zg2 = 5
    a = 6
    s3 = 1
    s4 = 2
    sp3 = 1
    sp4 = 2
    gs3 = 1
    gs4 = 2
    pw1 = 1
    pw2 = 2
    select case (name)
    case ('threads_bitwise', 'batched_single')
      o%threads = 1
      st = peakmom_eval_tested_pairs(64, vbt, vbs, k, -0.2_dp, 1, 1, 1, 3, 3, &
           c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 1, o, &
           c_loc(zb), c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, eb, &
           stb)
      o%threads = 4
      if (name.eq.'threads_bitwise') then
        st2 = peakmom_eval_tested_pairs(64, vbt, vbs, k, -0.2_dp, 1, 1, 1, 3, 3, &
             c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 1, &
             o, c_loc(zb2), c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, &
             eb, stb)
        call check(st.eq.0 .and. st2.eq.0 .and. all(abs(zb - zb2).le.0), &
             'bitwise identical at 1 and 4 threads')
      else
        st2 = peakmom_eval_tested_pair(vbt(:, 5), vbs(:, 5), k, -0.2_dp, 1, 1, 1, 3, 3, &
             c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 1, &
             o, c_loc(a), c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, &
             est)
        call check(st.eq.0 .and. st2.eq.0 .and. all(abs(a - zb(:, :, 5)).le.0), &
             'batched equals single call')
      end if
    case ('blocks_stacked')
      ! Blocks of two lists against the stacked pairs, on the thread pool.
      o%threads = 4
      st = peakmom_eval_tested_blocks(4, vbs(:, 1:4), 4, vbs(:, 9:12), k, -0.2_dp, 1, 1, &
           1, 3, 3, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, &
           c_null_ptr, 1, 0, o, c_loc(zg), c_null_ptr, c_null_ptr, c_null_ptr, &
           c_null_ptr, c_null_ptr, eg, stg)
      do i = 1, 16
        vp(:, i) = vbs(:, mod(i - 1, 4) + 1)
        vp(:, 16 + i) = vbs(:, 9 + (i - 1)/4)
      end do
      st2 = peakmom_eval_tested_pairs(16, vp(:, 1:16), vp(:, 17:32), k, -0.2_dp, 1, 1, &
           1, 3, 3, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, &
           c_null_ptr, 1, o, c_loc(zh), c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, &
           c_null_ptr, eb, stb)
      call check(st.eq.0 .and. st2.eq.0 .and. &
           all(abs(reshape(zg, [3, 3, 16]) - zh).le.0), &
           'blocks of two lists equal the stacked pairs')
    case ('sym_fill')
      o%threads = 4
      st = peakmom_eval_tested_blocks(4, vbs(:, 1:4), 4, vbs(:, 1:4), k, -0.2_dp, 1, 1, &
           1, 3, 3, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, &
           c_null_ptr, 5, 0, o, c_loc(zg), c_null_ptr, c_loc(zg2), c_null_ptr, &
           c_loc(r4g), c_null_ptr, eg, stg)
      st2 = peakmom_eval_tested_blocks(4, vbs(:, 1:4), 4, vbs(:, 1:4), k, -0.2_dp, 1, 1, &
           1, 3, 3, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, &
           c_null_ptr, 5, 1, o, c_loc(zh), c_null_ptr, c_loc(zb), c_null_ptr, &
           c_loc(r4h), c_null_ptr, eg, stg)
      call check(st.eq.0 .and. st2.eq.0 .and. &
           maxval(abs(reshape(zh, [3, 3, 4, 4]) - zg)).le.10*o%tol*maxval(abs(zg)) .and. &
           maxval(abs(reshape(zb(:, :, 1:16), [3, 3, 4, 4]) - zg2)).le. &
           10*o%tol*maxval(abs(zg2)), 'symmetric fill equals the full fill')
    case ('far_guard_mixed')
      ! Copies of the cap at gap/d 0.97 and 1.03 share its far ladder of degree 13: the
      ! guard rung of the pair below distance ratio 1 runs alone, the other pair joins.
      o%threads = 1
      do i = 1, 2
        vbt(:, i) = cap + [0.0_dp, 0.91_dp + 0.06_dp*i, 0.0_dp, 0.0_dp, &
             0.91_dp + 0.06_dp*i, 0.0_dp, 0.0_dp, 0.91_dp + 0.06_dp*i, 0.0_dp]
      end do
      st = peakmom_eval_tested_blocks(2, vbt(:, 1:2), 1, cap, k, -0.2_dp, 1, 1, 1, 3, 3, &
           c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 1, 0, &
           o, c_loc(zb), c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, eg, &
           stg)
      ok = st.eq.0
      do i = 1, 2
        st2 = peakmom_eval_tested_pair(vbt(:, i), cap, k, -0.2_dp, 1, 1, 1, 3, 3, &
             c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 1, &
             o, c_loc(a), c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, &
             est)
        ok = ok .and. st2.eq.0 .and. all(abs(a - zb(:, :, i)).le.0)
      end do
      call check(ok, 'far pairs on both sides of distance ratio 1 in one block equal &
           &single calls')
    case ('threaded_points_pw')
      ! Threaded point potentials and plane-wave moments equal the serial ones.
      o%threads = 1
      st = peakmom_eval_point_moments(vt, k, 0.0_dp, 1, 16, pts, o, s3, sp3, gs3, est)
      st2 = peakmom_eval_pw_moments(vt, k, 0.0_dp, 1, 130, dirs, o, pw1, est)
      o%threads = 4
      st = max(st, peakmom_eval_point_moments(vt, k, 0.0_dp, 1, 16, pts, o, s4, sp4, &
           gs4, est))
      st2 = max(st2, peakmom_eval_pw_moments(vt, k, 0.0_dp, 1, 130, dirs, o, pw2, est))
      call check(st.eq.0 .and. st2.eq.0 .and. all(abs(s3 - s4).le.0) .and. &
           all(abs(sp3 - sp4).le.0) .and. all(abs(gs3 - gs4).le.0) .and. &
           all(abs(pw1 - pw2).le.0), &
           'threaded points and directions equal the serial ones')
    case default
      call check(.false., 'unknown check '//name)
    end select

! Finished
    return
  end subroutine one

end program test_batch
