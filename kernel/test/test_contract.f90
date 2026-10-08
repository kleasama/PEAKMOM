! C ABI contract: version, default options, the status of every entry on invalid and
! non-finite input, and est of the fixed-order modes.  Runs the checks named on the
! command line, each from the default options.

program test_contract
! Constants
  use, intrinsic :: iso_c_binding, only: c_double, c_double_complex, c_int, c_int64_t, &
       c_loc, c_null_ptr
  use pm_kinds, only: dp
! Interfaces
  use pm_api, only: peakmom_opts, peakmom_version, peakmom_opts_default, &
       peakmom_basis_builtin, peakmom_eval_moments_pair, peakmom_eval_pw_moments, &
       peakmom_eval_tested_pair, peakmom_eval_tested_blocks
  use test_common, only: vt, vs, unit, cap, k, check, run_checks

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
    real(c_double), parameter :: nan = transfer(-1_c_int64_t, 1.0_c_double)
    real(c_double), target :: fk(3, 3, 3), df(3, 3), dn(3, 3), r4(3, 3)
    real(c_double) :: vbs(9, 4), dirs(3, 1), eg(16), est, eb
    complex(c_double_complex), target :: zl(3, 3), zk(3, 3), a(3, 3), zd(3, 3, 4)
    complex(c_double_complex), target :: zg(3, 3, 4, 4)
    complex(c_double_complex) :: pm(3, 1)
    integer(c_int) :: v(3), p, nbf, stg(16)
    integer :: st, st2, i

    select case (name)
    case ('version')
      st = peakmom_version(v(1), v(2), v(3))
      call check(st.eq.0 .and. all(v.eq.[1, 2, 0]), 'version 1.2.0')
    case ('opts_default')
      st = peakmom_opts_default(o)
      call check(st.eq.0 .and. o%tol.eq.1.0e-8_dp .and. o%far_ratio.eq.0.25_dp .and. &
           o%snap.eq.1.0e-10_dp .and. o%fixed_order.eq.0 .and. o%threads.eq.0, &
           'opts default')
    case ('static_accepted')
      o%tol = 1.0e-12_dp
      st = peakmom_eval_moments_pair(vt, vt, 0.0_dp, 0.0_dp, 2, 1, o, c_loc(zd), &
           c_null_ptr, c_null_ptr, c_null_ptr, est)
      call check(st.eq.0, 'static moments accepted')
    case ('p4_rejected')
      st = peakmom_eval_moments_pair(vt, vt, 1.0_dp, 0.0_dp, 4, 1, o, c_loc(zd), &
           c_null_ptr, c_null_ptr, c_null_ptr, est)
      call check(st.eq.2, 'p = 4 rejected')
    case ('null_b_rejected')
      st = peakmom_eval_moments_pair(vt, vt, 1.0_dp, 0.0_dp, 1, 2, o, c_loc(zd), &
           c_null_ptr, c_null_ptr, c_null_ptr, est)
      call check(st.eq.1, 'null B rejected')
    case ('nan_vertex_rejected')
      st = peakmom_eval_moments_pair([vt(1:8), nan], vs, 1.0_dp, 0.0_dp, 1, 1, o, &
           c_loc(zd), c_null_ptr, c_null_ptr, c_null_ptr, est)
      call check(st.eq.3, 'NaN vertex rejected')
    case ('degenerate_rejected')
      st = peakmom_eval_moments_pair([vt(1:3), vt(1:3), vt(4:6)], vs, 1.0_dp, 0.0_dp, 1, &
           1, o, c_loc(zd), c_null_ptr, c_null_ptr, c_null_ptr, est)
      call check(st.eq.4, 'degenerate triangle rejected')
    case ('sym_nl_rejected')
      do i = 1, 4
        vbs(:, i) = vt + reshape(spread([1.2_dp + 0.05_dp*i, 0.3_dp, -0.2_dp], 2, 3), [9])
      end do
      st = peakmom_eval_tested_blocks(4, vbs, 4, vbs, k, -0.2_dp, 1, 1, 1, 3, 3, &
           c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 2, 1, &
           o, c_null_ptr, c_loc(zg), c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, eg, &
           stg)
      call check(st.eq.2, 'symmetric fill rejected for nL')
    case ('pw_overflow_nonfinite')
      dirs(:, 1) = [0.0_dp, 0.6_dp, 0.8_dp]
      st = peakmom_eval_pw_moments(vs - 3000.0_dp, 2.0_dp, 0.5_dp, 1, 1, dirs, o, pm, est)
      call check(st.eq.3, 'overflowing plane-wave moments reported as non-finite')
    case ('tables_degenerate_rejected')
      st = peakmom_basis_builtin(1, vs, p, nbf, fk, df, dn)
      st = peakmom_eval_tested_pair([vt(1:6), 2*vt(4:6) - vt(1:3)], vs, k, 0.0_dp, 0, 1, &
           1, 3, 3, c_loc(fk), c_loc(df), c_loc(dn), c_null_ptr, c_null_ptr, c_null_ptr, &
           1, o, c_loc(a), c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, &
           est)
      call check(st.eq.4, 'degenerate triangle with caller tables rejected')
    case ('nan_k_rejected')
      st = peakmom_eval_tested_pair(vt, vt, nan, 0.0_dp, 1, 1, 1, 3, 3, c_null_ptr, &
           c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 4, o, c_null_ptr, &
           c_null_ptr, c_loc(zk), c_null_ptr, c_loc(r4), c_null_ptr, est)
      call check(st.eq.3, 'NaN k of a K-only self pair rejected')
    case ('nan_direction_rejected')
      dirs(:, 1) = [nan, 0.6_dp, 0.8_dp]
      st = peakmom_eval_pw_moments(vs, 2.0_dp, 0.0_dp, 1, 1, dirs, o, pm, est)
      call check(st.eq.3, 'NaN direction rejected as non-finite')
    case ('kd_above_1e8_rejected')
      st = peakmom_eval_moments_pair(vt, vs, 2.0e8_dp, 0.0_dp, 1, 1, o, c_loc(zd), &
           c_null_ptr, c_null_ptr, c_null_ptr, est)
      call check(st.eq.2, '|k| diam above 1e8 rejected')
    case ('fixed_order_below_m1_rejected')
      o%fixed_order = -2
      st = peakmom_eval_moments_pair(vt, vs, 1.0_dp, 0.0_dp, 1, 1, o, c_loc(zd), &
           c_null_ptr, c_null_ptr, c_null_ptr, est)
      call check(st.eq.2, 'fixed_order below -1 rejected')
    case ('fixed_order_no_estimate')
      o%tol = 1.0e-10_dp
      o%fixed_order = 8
      st = peakmom_eval_moments_pair(unit, unit + [0.0_dp, 0.0_dp, 0.3_dp, 0.0_dp, &
           0.0_dp, 0.3_dp, 0.0_dp, 0.0_dp, 0.3_dp], 12.0_dp, 0.0_dp, 1, 1, o, c_loc(zd), &
           c_null_ptr, c_null_ptr, c_null_ptr, est)
      call check(st.eq.0 .and. est.lt.0, 'fixed order near pair reports no estimate')
    case ('fixed_order_far_top')
      ! Orders above the top far rule (degree 40) take it, the edges of B and D too (B15).
      zg(:, :, :, 1:2) = 1
      zg(:, :, :, 3:4) = 2
      do i = 1, 2
        o%fixed_order = merge(40, 64, i.eq.1)
        stg(i) = peakmom_eval_moments_pair(vt, vs, k, 0.0_dp, 1, 15, o, &
             c_loc(zg(1, 1, 4, 2*i - 1)), c_loc(zg(1, 1, 1, 2*i - 1)), &
             c_loc(zg(1, 1, 4, 2*i)), c_loc(zg(1, 1, 1, 2*i)), eg(i))
      end do
      call check(all(stg(1:2).eq.0) .and. &
           all(abs(zg(:, :, :, 1:2) - zg(:, :, :, 3:4)).le.0), &
           'far pair at fixed order 64: A, B, C, D of the rule of degree 40')
    case ('near_kd70_not_met')
      o%tol = 1.0e-4_dp
      st = peakmom_eval_moments_pair(unit, unit + [0.0_dp, 0.0_dp, 0.02_dp, 0.0_dp, &
           0.0_dp, 0.02_dp, 0.0_dp, 0.0_dp, 0.02_dp], 70.0_dp, 0.0_dp, 1, 1, o, &
           c_loc(zd), c_null_ptr, c_null_ptr, c_null_ptr, est)
      call check(st.eq.5 .and. est.ge.1.0e-2_dp, 'under-resolved near pair not met')
    case ('trusted_est_is_tol')
      st = peakmom_eval_tested_pair(vt, vs, k, 0.0_dp, 1, 1, 1, 3, 3, c_null_ptr, &
           c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 1, o, c_loc(zl), &
           c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, est)
      o%fixed_order = -1
      st2 = peakmom_eval_tested_pair(vt, vs, k, 0.0_dp, 1, 1, 1, 3, 3, c_null_ptr, &
           c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 1, o, c_loc(a), &
           c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, eb)
      call check(st.eq.0 .and. st2.eq.0 .and. eb.eq.o%tol .and. &
           maxval(abs(a - zl)).le.1.0e-5_dp*maxval(abs(zl)), &
           'trusted orders: est is the tolerance, and within 1e-5 of the ladder')
    case ('trusted_floor')
      ! The self pair of a cap of height 1e-6: its rounding floor 4e-10 stays above tol.
      o%tol = 1.0e-13_dp
      o%fixed_order = -1
      st = peakmom_eval_moments_pair(cap, cap, 0.0_dp, 0.0_dp, 1, 1, o, c_loc(zl), &
           c_null_ptr, c_null_ptr, c_null_ptr, est)
      call check(st.eq.5 .and. est.gt.1.0e-13_dp, &
           'trusted orders: the rounding floor stays')
    case default
      call check(.false., 'unknown check '//name)
    end select

! Finished
    return
  end subroutine one

end program test_contract
