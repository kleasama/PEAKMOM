! C ABI contract: version, default options, the status of every entry on invalid and
! non-finite input, est of the fixed-order modes and the error of status 0 on far pairs
! at small gap ratios.  Runs the checks named on the command line, each from the default
! options.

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
    real(c_double), parameter :: needle(9) = [0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, &
         0.0_dp, 1.0_dp, 1.0e-3_dp, 0.0_dp]
    real(c_double), parameter :: equi(9) = [0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, &
         0.0_dp, 0.5_dp, 0.8660254037844386_dp, 0.0_dp]
    real(c_double) :: vbs(9, 4), dirs(3, 1), eg(16), x(3), y(2), est, eb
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
    case ('far_needle_260', 'far_needle_297', 'far_needle_260_blocks')
      ! A needle above its copy at k d 2.4: gap/d 0.26 at tol 1e-10, 0.297 at tol 1e-8.
      o%tol = merge(1.0e-8_dp, 1.0e-10_dp, name.eq.'far_needle_297')
      x = [0.0_dp, 0.0_dp, merge(0.297_dp, 0.26_dp, name.eq.'far_needle_297')]
      call far_rung(needle, needle + [x, x, x], 2.3999988000009_dp, 1, &
           name(15:).eq.'_blocks', o, 'needle above its copy at gap/d 0.'//name(12:14))
    case ('far_side_276', 'far_side_280', 'far_side_295')
      ! A small triangle facing an edge of an equilateral one in its plane, tol 1e-10:
      ! gap/d 0.276 at k 0.3, order 1; 0.28 and 0.295 at k 2.4, order 2.
      o%tol = 1.0e-10_dp
      y = [0.31277350269189624_dp, 0.2954529946162075_dp]
      if (name.eq.'far_side_276') y = [0.29367350269189624_dp, 0.2763529946162075_dp]
      if (name.eq.'far_side_280') y = [0.29732050807568877_dp, 0.28_dp]
      p = merge(1, 2, name.eq.'far_side_276')
      call far_rung(equi, [0.49_dp, -y(1), 0.0_dp, 0.51_dp, -y(1), 0.0_dp, 0.5_dp, &
           -y(2), 0.0_dp], merge(0.3_dp, 2.4_dp, p.eq.1), p, .false., o, &
           'small triangle facing an edge at gap/d 0.'//name(10:12))
    case default
      call check(.false., 'unknown check '//name)
    end select

! Finished
    return
  end subroutine one


!=========================================================================================
! The moments A, B, C, D at order p, or the RWG blocks L, nL, K, nK, of the far pair
! (xt, xs) against fixed order 40, the first family at its own scale and the others at
! least at 1e-3 of it (d = 1): within 10 tol at status 0, or within 10 est at status 5.
! The first rung of these pairs compares two rules of nearly equal error (1.2.0: status 0
! at 11-40 tol).

  subroutine far_rung(xt, xs, kr, p, blocks, o, what)
    implicit none

! Parameters
    real(c_double), intent(in) :: xt(9), xs(9), kr
    integer, intent(in) :: p
    logical, intent(in) :: blocks
    type(peakmom_opts), intent(inout) :: o
    character(len=*), intent(in) :: what

! Local variables
    complex(c_double_complex), target :: x(108, 4, 2)
    real(c_double), target :: r4(9, 2)
    real(c_double) :: est(2), e, f
    integer :: st(2), n(4), j, l

    n = ((p + 1)*(p + 2)/2)**2*merge([1, 1, 1, 1], [1, 3, 1, 3], blocks)
    do j = 1, 2
      x(:, :, j) = j
      if (j.eq.2) o%fixed_order = 40
      if (blocks) then
        st(j) = peakmom_eval_tested_pair(xt, xs, kr, 0.0_dp, 1, 1, 1, 3, 3, c_null_ptr, &
             c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 15, o, &
             c_loc(x(1, 1, j)), c_loc(x(1, 2, j)), c_loc(x(1, 3, j)), c_loc(x(1, 4, j)), &
             c_loc(r4(1, 1)), c_loc(r4(1, 2)), est(j))
      else
        st(j) = peakmom_eval_moments_pair(xt, xs, kr, 0.0_dp, p, 15, o, &
             c_loc(x(1, 1, j)), c_loc(x(1, 2, j)), c_loc(x(1, 3, j)), c_loc(x(1, 4, j)), &
             est(j))
      end if
    end do
    f = maxval(abs(x(1:n(1), 1, 2)))
    e = 0
    do l = 1, 4
      e = max(e, maxval(abs(x(1:n(l), l, 1) - x(1:n(l), l, 2)))/ &
           max(maxval(abs(x(1:n(l), l, 2))), merge(f, 1.0e-3_dp*f, l.eq.1)))
    end do
    call check(st(2).eq.0 .and. ((st(1).eq.0 .and. e.le.10*o%tol) .or. &
         (st(1).eq.5 .and. e.le.10*est(1))), 'far pair, '//what//': '// &
         trim(merge('L, nL, K and nK', 'A, B, C and D  ', blocks))// &
         ' within 10 tol of order 40')

! Finished
    return
  end subroutine far_rung

end program test_contract
