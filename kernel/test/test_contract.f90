! C ABI contract: version, default options, the status of every entry on invalid and
! non-finite input, est of the fixed-order modes and the error of status 0 on far pairs
! at small gap ratios and on near pairs of a thin triangle.  Runs the checks named on the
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
      call rung(needle, needle + [x, x, x], 2.3999988000009_dp, 1, &
           name(15:).eq.'_blocks', .true., o, &
           'needle above its copy at gap/d 0.'//name(12:14))
    case ('far_side_276', 'far_side_280', 'far_side_295')
      ! A small triangle facing an edge of an equilateral one in its plane, tol 1e-10:
      ! gap/d 0.276 at k 0.3, order 1; 0.28 and 0.295 at k 2.4, order 2.
      o%tol = 1.0e-10_dp
      y = [0.31277350269189624_dp, 0.2954529946162075_dp]
      if (name.eq.'far_side_276') y = [0.29367350269189624_dp, 0.2763529946162075_dp]
      if (name.eq.'far_side_280') y = [0.29732050807568877_dp, 0.28_dp]
      p = merge(1, 2, name.eq.'far_side_276')
      call rung(equi, [0.49_dp, -y(1), 0.0_dp, 0.51_dp, -y(1), 0.0_dp, 0.5_dp, &
           -y(2), 0.0_dp], merge(0.3_dp, 2.4_dp, p.eq.1), p, .false., .true., o, &
           'small triangle facing an edge at gap/d 0.'//name(10:12))
    case ('near_edge_0', 'near_edge_1', 'near_edge_3', 'near_edge_4')
      call near_edge(name, o)
    case default
      call check(.false., 'unknown check '//name)
    end select

! Finished
    return
  end subroutine one


!=========================================================================================
! The moments A, B, C, D at order p, or the RWG blocks L, nL, K, nK, of the pair (xt, xs)
! against a reference, the first family at its own scale and the others at least at 1e-3
! of it (d = 1): a far pair within 10 tol of fixed order 40 at status 0 (its first rung
! compared two rules of nearly equal error, B14), a near pair within tol of tol 1e-12
! (B17); at status 5 within 10 est.  The reference at status 0, or 5 with est within tol.

  subroutine rung(xt, xs, kr, p, blocks, far, o, what)
    implicit none

! Parameters
    real(c_double), intent(in) :: xt(9), xs(9), kr
    integer, intent(in) :: p
    logical, intent(in) :: blocks, far
    type(peakmom_opts), intent(inout) :: o
    character(len=*), intent(in) :: what

! Local variables
    complex(c_double_complex), target :: x(108, 4, 2)
    real(c_double), target :: r4(9, 2)
    real(c_double) :: est(2), e, f, t
    integer :: st(2), n(4), j, l

    t = o%tol
    n = ((p + 1)*(p + 2)/2)**2*merge([1, 1, 1, 1], [1, 3, 1, 3], blocks)
    do j = 1, 2
      x(:, :, j) = j
      if (j.eq.2 .and. far) o%fixed_order = 40
      if (j.eq.2 .and. .not. far) o%tol = 1.0e-12_dp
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
    call check(any(st(2).eq.[0, 5]) .and. est(2).le.t .and. ((st(1).eq.0 .and. &
         e.le.merge(10, 1, far)*t) .or. (st(1).eq.5 .and. e.le.10*est(1))), &
         trim(merge('far ', 'near', far))//' pair, '//what//': '// &
         trim(merge('L, nL, K and nK', 'A, B, C and D  ', blocks))//' within '// &
         trim(merge('10 tol of order 40', 'tol of tol 1e-12  ', far)))

! Finished
    return
  end subroutine rung


!=========================================================================================
! The pair near_edge_<c> of research Note 8 (cases 0, 1, 3, 4): a thin triangle, diam^2/2A
! 150 to 2.7e5, within r 0.25 of an edge of its partner at k d 7.2, order 1, tol 1e-3,
! 1e-6, 1e-9, 1e-9.  The near route took the closed forms of the thin source: status 0
! with D at 13.6, 4.1 and 2.7 tol and B at 2.05 tol (B17, 1.2.0).

  subroutine near_edge(name, o)
    implicit none

! Parameters
    character(len=*), intent(in) :: name
    type(peakmom_opts), intent(inout) :: o

! Local variables
    real(c_double), parameter :: g(19, 4) = reshape([-0.10399058992591187_dp, &
         -0.36640895080078195_dp, 0.0436028807338496_dp, 0.5579816360671477_dp, &
         0.3479248602490237_dp, -0.18337724704136826_dp, 0.2269927276815264_dp, &
         -0.009239718846677718_dp, -0.069888014164402_dp, 1.1673412910384038_dp, &
         0.10331485061945067_dp, -0.17867102009215177_dp, 0.7910033525894902_dp, &
         0.5408392022482839_dp, 0.25798024977766454_dp, 0.7940199654162143_dp, &
         0.3074019763853365_dp, -0.7143869450764527_dp, 7.2_dp, -0.40256931151308417_dp, &
         -0.10621239109927136_dp, 0.326913148007466_dp, 0.4645029063826913_dp, &
         0.3824196885698309_dp, 0.2298334916857166_dp, 0.030922097797245807_dp, &
         0.13816374157857245_dp, 0.2782765485636988_dp, -0.873310286596202_dp, &
         0.44598712415183783_dp, -0.1291210802241804_dp, -0.6462679972938971_dp, &
         -0.3904804694971211_dp, 0.36965117606468795_dp, -0.6291436386939188_dp, &
         0.48344478889036524_dp, 0.21046786584592214_dp, 7.2_dp, 0.21090855591943308_dp, &
         0.5794574740494314_dp, 0.054895438126961675_dp, 0.15807539872255133_dp, &
         -0.20481658284459003_dp, 0.6730563081143807_dp, 0.1562512107423826_dp, &
         -0.20858916481890652_dp, 0.6681140415805291_dp, -0.6002563657167421_dp, &
         0.16630155963318424_dp, -0.5765873999357752_dp, -0.6258945001823178_dp, &
         0.1140306512716984_dp, -0.1769322616764536_dp, 0.13689414688751766_dp, &
         0.596708064036334_dp, -0.055665752531159685_dp, 7.199848855033355_dp, &
         0.29173479737683555_dp, 0.2455258871315517_dp, 0.15752957868688783_dp, &
         0.1014832882212845_dp, -0.49496830910776407_dp, 0.8021013036329367_dp, &
         0.09746294385508833_dp, -0.4945427804217047_dp, 0.8014035146309895_dp, &
         0.08941353645124284_dp, -0.7476688172798808_dp, 1.0991673270674058_dp, &
         -0.10958723055461139_dp, -0.3133224755528595_dp, 0.22067888083749948_dp, &
         -0.10685913173429429_dp, -0.31037551122399376_dp, 0.22151794641758232_dp, &
         7.199939408614149_dp], [19, 4])
    integer :: c

    c = index('0134', name(11:11))
    o%tol = merge(1.0e-3_dp, merge(1.0e-6_dp, 1.0e-9_dp, c.eq.2), c.eq.1)
    call rung(g(1:9, c), g(10:18, c), g(19, c), 1, .false., .false., o, &
         'thin triangle by an edge, Note 8 case '//name(11:11))

! Finished
    return
  end subroutine near_edge

end program test_contract
