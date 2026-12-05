! C ABI contract: version, default options, the status and the last error of every entry
! on each input error and of the batches over items, the floating-point environment of a
! call, est of the fixed-order modes, the error of status 0 on far pairs at small gap
! ratios and on near pairs of a thin triangle, A and C of triangles within 5.3e-10 of the
! plane of their partner, also turned, A of a near pair within six ulps of the stress.py
! far pair, nL of a needle above its copy on its own norm, and fixed_order -1 outside
! the calibrated routes and angles as honest as order 0.
! Runs the checks named on the command line, each from the default options.

program test_contract
! Constants
  use, intrinsic :: iso_c_binding, only: c_double, c_double_complex, c_int, c_int64_t, &
       c_char, c_null_char, c_ptr, c_loc, c_null_ptr
  use, intrinsic :: ieee_arithmetic, only: ieee_round_type, ieee_up, operator(==), &
       ieee_get_rounding_mode, ieee_set_rounding_mode, ieee_set_underflow_mode, &
       ieee_class, ieee_positive_denormal
  use pm_kinds, only: dp
! Interfaces
  use pm_api, only: peakmom_opts, peakmom_version, peakmom_opts_default, &
       peakmom_get_last_error, peakmom_basis_builtin, peakmom_eval_moments_pair, &
       peakmom_eval_point_moments, peakmom_eval_pw_moments, peakmom_eval_tested_pair, &
       peakmom_eval_tested_pairs, peakmom_eval_tested_blocks
  use test_common, only: vt, vs, unit, cap, k, check, run_checks

  implicit none

! Constant definitions
  real(c_double), parameter :: nan = transfer(-1_c_int64_t, 1.0_c_double)
  real(c_double), parameter :: inf = transfer(9218868437227405312_c_int64_t, 1.0_c_double)
! Built-in RWG functions, or caller tables from the 45 entries of tab (fk, df, dnxf).
  integer, parameter :: rwg = 1, tables = 0
! The text of each status 1 to 6.
  character(len=25), parameter :: txt(6) = [character(len=25) :: 'null argument', &
       'invalid argument', 'nonfinite input or result', 'degenerate triangle', &
       'tolerance not met', 'overlapping triangles']

! The runtime's setter of the thread's last error, and the entry to and exit from the
! floating-point environment of a call.
  interface
    subroutine lasterr_set(msg, n) bind(c, name='pm_lasterr_set')
      import :: c_char, c_int
      character(kind=c_char), intent(in) :: msg(*)
      integer(c_int), value :: n
    end subroutine lasterr_set

    integer(c_int) function fpenv_enter() bind(c, name='pm_fpenv_enter')
      import :: c_int
    end function fpenv_enter

    subroutine fpenv_leave(saved) bind(c, name='pm_fpenv_leave')
      import :: c_int
      integer(c_int), value :: saved
    end subroutine fpenv_leave

    integer(c_int) function x87_rounds() bind(c, name='x87_rounds')
      import :: c_int
    end function x87_rounds
  end interface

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
    real(c_double), parameter :: needle(9) = [0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, &
         0.0_dp, 1.0_dp, 1.0e-3_dp, 0.0_dp]
    real(c_double), parameter :: equi(9) = [0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, &
         0.0_dp, 0.5_dp, 0.8660254037844386_dp, 0.0_dp]
    ! Partners cut into pieces: of equi, piercing it and overlapping in its plane; of
    ! fold, in contact at the common vertex, folded by 0.047 rad (near-coplanar corpora).
    real(c_double), parameter :: cut(9, 3) = reshape([0.3_dp, 0.3_dp, -0.4_dp, 0.7_dp, &
         0.2_dp, 0.5_dp, 0.4_dp, 0.6_dp, 0.3_dp, 0.2_dp, 0.1_dp, 0.0_dp, 1.1_dp, 0.3_dp, &
         0.0_dp, 0.4_dp, 0.9_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.17821791477506088_dp, &
         -0.03221521267061497_dp, 0.003807867172714976_dp, 0.9209444917257056_dp, &
         0.24206387207999153_dp, 0.03502568518055166_dp], [9, 3])
    real(c_double), parameter :: fold(9) = [0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, &
         0.0_dp, 0.8806768100638049_dp, 0.8510530749448306_dp, 0.0_dp]
    ! Gaps of composed_floor, as stress.py steps them.
    real(c_double), parameter :: gaps(3) = [0.2_dp, 0.23000000000000004_dp, &
         0.25000000000000006_dp]
    real(c_double) :: eg(16), x(3), y(2), est, eb
    complex(c_double_complex), target :: zl(3, 3), a(3, 3), zd(3, 3, 4)
    complex(c_double_complex), target :: zg(3, 3, 4, 4)
    real(c_double), volatile :: w(4)
    type(ieee_round_type) :: rm
    integer(c_int) :: v(3), p, stg(16), fp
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
    case ('status_moments_pair')
      call status_pair(o)
    case ('status_points')
      call status_points(o)
    case ('status_plane_waves')
      call status_pw(o)
    case ('status_tested_pair')
      call status_tested(o)
    case ('status_batches')
      call status_batches(o)
    case ('status_basis')
      call status_basis()
    case ('last_error')
      call last_error(o)
    case ('fpenv')
      ! Under upward rounding and flush to zero, a call computes in x87 53-bit precision
      ! and SSE round-to-nearest without flush to zero (B28), then restores the caller's
      ! modes (flush to zero as before the call: valgrind ignores it); the in-call
      ! quotient by its class, as the caller's DAZ (ifx) reads it as 0 (B34); x86 only,
      ! else exit 77, skipped.
      if (x87_rounds().lt.0) stop 77
      call ieee_set_rounding_mode(ieee_up)
      call ieee_set_underflow_mode(.false.)
      w = [1.0_dp, tiny(1.0_dp), tiny(1.0_dp), tiny(1.0_dp)]
      w(3) = w(3)/2
      fp = fpenv_enter()
      p = x87_rounds()
      w(1) = w(1) + 2.0_dp**(-60)
      w(2) = w(2)/2
      call fpenv_leave(fp)
      w(4) = w(4)/2
      call ieee_get_rounding_mode(rm)
      call check(p.eq.1 .and. w(1).eq.1 .and. ieee_class(w(2)).eq.ieee_positive_denormal &
           .and. w(4).eq.w(3) .and. rm.eq.ieee_up, &
           'x87 53-bit, SSE nearest, no flush to zero in a call; caller''s modes back')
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
    case ('trusted_pieces')
      ! At tol 1e-6, pairs cut into pieces, outside the calibrated routes, run as at 0
      ! under -1 (B37): the piercing pair and the fold at k 24, a piece pair left out
      ! (B30), at status 5, the fold with the est of order 0; the coplanar pair at 0.
      o%tol = 1.0e-6_dp
      do i = 1, 4
        o%fixed_order = merge(0, -1, i.eq.4)
        stg(i) = peakmom_eval_moments_pair(merge(fold, equi, i.ge.3), cut(:, min(i, 3)), &
             merge(24.0_dp, 2.4_dp, i.ge.3), 0.0_dp, 1, 15, o, c_loc(zg(1, 1, 4, 1)), &
             c_loc(zg(1, 1, 1, 1)), c_loc(zg(1, 1, 4, 2)), c_loc(zg(1, 1, 1, 2)), eg(i))
      end do
      call check(all(stg(1:4).eq.[5, 0, 5, 5]) .and. abs(eg(3) - eg(4)).le.0, &
           'trusted orders: a piece pair left out is reported')
    case ('trusted_outside')
      call trusted_outside(o)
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
    case ('coplanar_lifted')
      call coplanar_lifted(equi, o)
    case ('near_plateau')
      call near_plateau(equi, o)
    case ('composed_floor')
      ! A needle above its copy at gap/d 0.2, 0.23 and 0.25 (near pairs), k d 0.3, tol
      ! 1e-8: nL, 3.5e-6 of L, sums edge terms that cancel 1e8-fold, so the rounding of
      ! the edge blocks leaves it up to 4.7e-8 off on its own 1-norm (B35). Against the
      ! far route at fixed order 40, which has no edge sums: within tol at status 0, 10
      ! est at status 5.
      i = 0
      do p = 1, 3
        x = [0.0_dp, 0.0_dp, gaps(p)]
        do st = 1, 2
          o%tol = 1.0e-8_dp
          o%fixed_order = merge(0, 40, st.eq.1)
          o%far_ratio = merge(0.25_dp, 0.05_dp, st.eq.1)
          stg(st) = peakmom_eval_tested_pair(needle, needle + [x, x, x], &
               0.2999998500001125_dp, 0.0_dp, 1, 1, 1, 3, 3, c_null_ptr, c_null_ptr, &
               c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 2, o, c_null_ptr, &
               c_loc(zd(1, 1, st)), c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, &
               eg(st))
        end do
        eb = sum(abs(zd(:, :, 1) - zd(:, :, 2)))/sum(abs(zd(:, :, 2)))
        if (stg(2).eq.0 .and. ((stg(1).eq.0 .and. eb.le.o%tol) .or. (stg(1).eq.5 .and. &
             eb.le.10*eg(1)))) i = i + 1
      end do
      call check(i.eq.3, 'needle above its copy: nL on its own norm within tol at '// &
           'status 0, 10 est at status 5')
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


!=========================================================================================
! peakmom_eval_moments_pair: p and parts out of range, each requested output null (an
! unrequested one may be), each option out of range (a snap of 0 or below is the
! default), a non-finite or degenerate triangle on either side, a non-finite k and
! |k| diam above 1e8.

  subroutine status_pair(o)
    implicit none

! Parameters
    type(peakmom_opts), intent(in) :: o

! Local variables
    character(len=*), parameter :: e = 'peakmom_eval_moments_pair: '
    character(len=14), parameter :: opt(11) = [character(len=14) :: 'tol 0', 'tol 1', &
         'tol NaN', 'far_ratio 0', 'far_ratio inf', 'far_ratio NaN', 'snap 1', &
         'fixed_order -2', 'fixed_order 65', 'snap 0', 'snap -1']
    character(len=4), parameter :: pl(4) = ['0 1 ', '4 1 ', '1 0 ', '1 16']
    integer, parameter :: pp(4) = [0, 4, 1, 1], parts(4) = [1, 1, 0, 16]
    type(peakmom_opts) :: ob(11)
    integer :: i

    do i = 1, 4
      call expect(pair(vt, vs, k, 0.0_dp, pp(i), parts(i), o, 0), 2, e, &
           'bad p or parts', 'moments, p and parts '//trim(pl(i)))
      call expect(pair(vt, vs, k, 0.0_dp, 1, 15, o, 2**(i - 1)), 1, e, &
           'null requested output', 'moments, null family '//achar(64 + i))
    end do
    call expect(pair(vt, vs, k, 0.0_dp, 1, 1, o, 14), 0, '', '', &
         'moments, the unrequested families null')
    ob = o
    ob(1)%tol = 0
    ob(2)%tol = 1
    ob(3)%tol = nan
    ob(4)%far_ratio = 0
    ob(5)%far_ratio = inf
    ob(6)%far_ratio = nan
    ob(7)%snap = 1
    ob(8)%fixed_order = -2
    ob(9)%fixed_order = 65
    ob(10)%snap = 0
    ob(11)%snap = -1
    do i = 1, 11
      call expect(pair(vt, vs, k, 0.0_dp, 1, 15, ob(i), 0), merge(2, 0, i.le.9), e, &
           txt(2), 'moments, '//trim(opt(i)))
    end do
    call expect(pair([vt(1:8), nan], vs, k, 0.0_dp, 1, 15, o, 0), 3, e, txt(3), &
         'moments, a NaN vertex of T')
    call expect(pair(vt, [vs(1:4), inf, vs(6:9)], k, 0.0_dp, 1, 15, o, 0), 3, e, txt(3), &
         'moments, an infinite vertex of S')
    call expect(pair(vt, vs, nan, 0.0_dp, 1, 15, o, 0), 3, e, txt(3), 'moments, NaN k')
    call expect(pair(vt, vs, k, -inf, 1, 15, o, 0), 3, e, txt(3), 'moments, Im k -inf')
    call expect(pair([vt(1:3), vt(1:3), vt(4:6)], vs, k, 0.0_dp, 1, 15, o, 0), 4, e, &
         txt(4), 'moments, a repeated vertex of T')
    call expect(pair(vt, [vs(1:6), 2*vs(4:6) - vs(1:3)], k, 0.0_dp, 1, 15, o, 0), 4, e, &
         txt(4), 'moments, S collinear')
    call expect(pair(vt, vs, 2.0e8_dp, 0.0_dp, 1, 15, o, 0), 2, e, txt(2), &
         'moments, |k| diam above 1e8')

! Finished
    return
  end subroutine status_pair


!=========================================================================================
! peakmom_eval_point_moments: p and the point count out of range, each output null (B23),
! then over the points (the message counts those in error): a NaN point, a degenerate or
! non-finite triangle, a non-finite k, |k| diam above 1e8 and an option out of range.

  subroutine status_points(o)
    implicit none

! Parameters
    type(peakmom_opts), intent(in) :: o

! Local variables
    character(len=*), parameter :: e = 'peakmom_eval_point_moments: '
    real(c_double), parameter :: x(3, 3) = reshape([0.5_dp, 0.3_dp, 0.4_dp, nan, &
         0.0_dp, 0.0_dp, 0.1_dp, 0.2_dp, 2.0_dp], [3, 3])
    character(len=*), parameter :: nul = 'null requested output'
    complex(c_double_complex) :: s(3, 3), sp(3, 3), gs(3, 3, 3)
    real(c_double) :: est
    type(peakmom_opts) :: ob

    ob = o
    ob%tol = 0
    call expect(points(vs, k, 0.0_dp, 0, 3, x, o), 2, e, 'bad p or npts', 'points, p 0')
    call expect(points(vs, k, 0.0_dp, 1, 0, x, o), 2, e, 'bad p or npts', &
         'points, no point')
    call expect(peakmom_eval_point_moments(vs, k, 0.0_dp, 1, 1, x, o, sp=sp, gs=gs, &
         est=est), 1, e, nul, 'points, S null')
    call expect(peakmom_eval_point_moments(vs, k, 0.0_dp, 1, 1, x, o, s=s, gs=gs, &
         est=est), 1, e, nul, 'points, S'' null')
    call expect(peakmom_eval_point_moments(vs, k, 0.0_dp, 1, 1, x, o, s=s, sp=sp, &
         est=est), 1, e, nul, 'points, grad S null')
    call expect(points(vs, k, 0.0_dp, 1, 3, x, o), 3, e//'1 of 3 points: ', txt(3), &
         'points, a NaN point')
    call expect(points([vs(1:3), vs(1:3), vs(4:6)], k, 0.0_dp, 1, 2, x(:, [1, 3]), o), &
         4, e//'2 of 2 points: ', txt(4), 'points, a degenerate triangle')
    call expect(points([vs(1:8), nan], k, 0.0_dp, 1, 2, x(:, [1, 3]), o), 3, &
         e//'2 of 2 points: ', txt(3), 'points, a NaN vertex')
    call expect(points(vs, inf, 0.0_dp, 1, 2, x(:, [1, 3]), o), 3, e//'2 of 2 points: ', &
         txt(3), 'points, k inf')
    call expect(points(vs, 2.0e8_dp, 0.0_dp, 1, 2, x(:, [1, 3]), o), 2, &
         e//'2 of 2 points: ', txt(2), 'points, |k| diam above 1e8')
    call expect(points(vs, k, 0.0_dp, 1, 2, x(:, [1, 3]), ob), 2, e//'2 of 2 points: ', &
         txt(2), 'points, tol 0')

! Finished
    return
  end subroutine status_points


!=========================================================================================
! peakmom_eval_pw_moments: p and the direction count out of range, the output null (B23),
! then a NaN or non-unit direction, a degenerate triangle, a non-finite k and moments
! that overflow.

  subroutine status_pw(o)
    implicit none

! Parameters
    type(peakmom_opts), intent(in) :: o

! Local variables
    character(len=*), parameter :: e = 'peakmom_eval_pw_moments: '
    real(c_double), parameter :: d(3, 3) = reshape([0.0_dp, 0.6_dp, 0.8_dp, nan, 0.0_dp, &
         0.0_dp, 0.0_dp, 0.0_dp, 2.0_dp], [3, 3])
    real(c_double) :: est

    call expect(waves(vs, k, 0.0_dp, 4, 1, d, o), 2, e, 'bad p or ndir', &
         'plane waves, p 4')
    call expect(waves(vs, k, 0.0_dp, 1, 0, d, o), 2, e, 'bad p or ndir', &
         'plane waves, no direction')
    call expect(peakmom_eval_pw_moments(vs, k, 0.0_dp, 1, 1, d, o, est=est), 1, e, &
         'null requested output', 'plane waves, P null')
    call expect(waves(vs, k, 0.0_dp, 1, 2, d, o), 3, e, ' directions: '//txt(3), &
         'plane waves, a NaN direction')
    call expect(waves(vs, k, 0.0_dp, 1, 2, d(:, [1, 3]), o), 2, e, &
         ' directions: '//txt(2), 'plane waves, a direction of length 2')
    call expect(waves([vs(1:6), 2*vs(4:6) - vs(1:3)], k, 0.0_dp, 1, 1, d, o), 4, e, &
         ' directions: '//txt(4), 'plane waves, a degenerate triangle')
    call expect(waves(vs, nan, 0.0_dp, 1, 1, d, o), 3, e, ' directions: '//txt(3), &
         'plane waves, NaN k')
    call expect(waves(vs - 3000.0_dp, 2.0_dp, 0.5_dp, 1, 1, d, o), 3, e, &
         ' directions: '//txt(3), 'plane waves, overflow at k = 2 + 0.5i 3000 away')

! Finished
    return
  end subroutine status_pw


!=========================================================================================
! peakmom_eval_tested_pair: p, ops, the family and nbf out of range, a requested block,
! identity term or table null, then over the pair: L at k = 0, tables not tangential to
! their triangle, a non-finite k, a degenerate triangle with tables and |k| diam above
! 1e8.

  subroutine status_tested(o)
    implicit none

! Parameters
    type(peakmom_opts), intent(in) :: o

! Local variables
    character(len=*), parameter :: e = 'peakmom_eval_tested_pair'
    character(len=*), parameter :: bad = ': bad counts, p, ops or family'
    real(c_double), target :: tab(45), ones(45)
    integer(c_int) :: p, nbf
    integer :: st

    st = peakmom_basis_builtin(1, vs, p, nbf, tab(1:27), tab(28:36), tab(37:45))
    ones = 1
    call expect(tested(vt, vs, k, rwg, 2, 3, 1, o, 0), 2, e, bad, 'blocks, RWG at p 2')
    call expect(tested(vt, vs, k, rwg, 1, 3, 1, o, 1), 1, e, ': null block or table', &
         'blocks, L null')
    call expect(tested(vt, vs, k, rwg, 1, 3, 0, o, 0), 2, e, bad, 'blocks, ops 0')
    call expect(tested(vt, vs, k, rwg, 1, 3, 4, o, 16), 1, e, ': null block or table', &
         'blocks, i4K null')
    call expect(tested(vt, vs, k, rwg, 1, 3, 16, o, 0), 2, e, bad, 'blocks, ops 16')
    call expect(tested(vt, vs, k, tables, 1, 3, 1, o, 0), 1, e, ': null block or table', &
         'blocks, tables null')
    call expect(tested(vt, vs, k, rwg, 1, 4, 1, o, 0), 2, e, bad, &
         'blocks, RWG with nbf 4')
    call expect(tested(vt, vs, k, 3, 1, 3, 1, o, 0), 2, e, bad, 'blocks, family 3')
    call expect(tested(vt, vs, 0.0_dp, rwg, 1, 3, 1, o, 0), 2, e, ': '//txt(2), &
         'blocks, L at k = 0')
    call expect(tested(vs, vs, k, tables, 1, 3, 1, o, 0, ones), 2, e, ': '//txt(2), &
         'blocks, tables not tangential')
    call expect(tested(vt, vs, nan, rwg, 1, 3, 4, o, 0), 3, e, ': '//txt(3), &
         'blocks, NaN k')
    call expect(tested([vt(1:6), 2*vt(4:6) - vt(1:3)], vs, k, tables, 1, 3, 1, o, 0, &
         tab), 4, e, ': '//txt(4), 'blocks, a degenerate triangle with tables')
    call expect(tested(vt, vs, 2.0e8_dp, rwg, 1, 3, 1, o, 0), 2, e, ': '//txt(2), &
         'blocks, |k| diam above 1e8')

! Finished
    return
  end subroutine status_tested


!=========================================================================================
! The batched entries return the first status of their pairs other than 0 and 5, else 5
! when a pair missed tol, with every pair's status and the count of those not met: the
! pairs (far, near at k d 70 at tol 1e-4, degenerate, non-finite), a near pair beside a
! far one, a grid of three test by three source triangles with one degenerate on four
! threads; counts out of range, and sym on lists, families or ops that do not allow it.

  subroutine status_batches(o)
    implicit none

! Parameters
    type(peakmom_opts), intent(inout) :: o

! Local variables
    character(len=*), parameter :: e = 'peakmom_eval_tested_'
    character(len=*), parameter :: sym = &
         'blocks: sym needs equal lists and families, ops in L, K'
    character(len=14), parameter :: what(4) = [character(len=14) :: 'nL', 'nK', &
         'families apart', 'lists apart']
    integer, parameter :: ns(4) = [3, 3, 3, 2], fs(4) = [1, 1, 2, 1]
    integer, parameter :: ops(4) = [2, 8, 1, 1]
    real(c_double) :: x(9, 4), y(9, 4), est(9)
    complex(c_double_complex), target :: z(3, 3, 9)
    integer(c_int) :: st(9)
    integer :: i

    o%tol = 1.0e-4_dp
    x = spread(unit, 2, 4)
    y = spread(unit + 0.02_dp*[0, 0, 1, 0, 0, 1, 0, 0, 1], 2, 4)
    x(:, 1) = 0.01_dp*unit
    y(:, 1) = 0.01_dp*unit + 0.1_dp
    x(4:6, 3) = x(1:3, 3)
    y(9, 4) = nan
    st = -1
    call expect(peakmom_eval_tested_pairs(4, x, y, 70.0_dp, 0.0_dp, rwg, rwg, 1, 3, 3, &
         c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 1, o, &
         c_loc(z), c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, est, st), &
         4, e//'pairs: 3 of 4 pairs: ', txt(4), 'pairs (far, near, degenerate, NaN)')
    call check(all(st(1:4).eq.[0, 5, 4, 3]) .and. est(2).gt.o%tol, &
         'pairs (far, near, degenerate, NaN): statuses 0, 5, 4, 3, est of the near '// &
         'above tol')
    call expect(peakmom_eval_tested_pairs(2, x, y, 70.0_dp, 0.0_dp, rwg, rwg, 1, 3, 3, &
         c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 1, o, &
         c_loc(z), c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, est, st), &
         5, e//'pairs: 1 of 2 pairs: ', txt(5), 'pairs (far, near)')
    call expect(peakmom_eval_tested_pairs(0, x, y, k, 0.0_dp, rwg, rwg, 1, 3, 3, &
         c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 1, o, &
         c_loc(z), c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, est, st), &
         2, e//'pairs: ', 'bad counts, p, ops or family', 'pairs, none')
    o%tol = 1.0e-8_dp
    o%threads = 4
    x(:, 1:3) = reshape([(vt + 2*i, i = 1, 3)], [9, 3])
    y(:, 1:3) = x(:, 1:3) + 0.5_dp
    x(4:6, 2) = x(1:3, 2)
    st = -1
    call expect(blocks(x, 3, y, rwg, 1, 0, o, est, st), 4, &
         e//'blocks: 3 of 9 pairs: ', txt(4), 'grid 3 x 3, test 2 degenerate')
    call check(all(reshape(st, [3, 3]).eq.spread([0, 4, 0], 2, 3)), &
         'grid 3 x 3, test 2 degenerate: status 4 on its row, 0 elsewhere')
    do i = 1, 4
      call expect(blocks(x, ns(i), x, fs(i), ops(i), 1, o, est, st), 2, e, sym, &
           'sym, '//trim(what(i)))
    end do

! Finished
    return
  end subroutine status_batches


!=========================================================================================
! peakmom_basis_builtin: a family other than RWG and n x RWG, a NaN vertex, a degenerate
! triangle.

  subroutine status_basis()
    implicit none

! Local variables
    character(len=*), parameter :: e = 'peakmom_basis_builtin: '
    real(c_double) :: fk(3, 3, 3), df(3, 3), dn(3, 3)
    integer(c_int) :: p, nbf

    call expect(peakmom_basis_builtin(0, vt, p, nbf, fk, df, dn), 2, e, &
         'family must be RWG or nxRWG', 'basis, family 0')
    call expect(peakmom_basis_builtin(1, [nan, vt(2:9)], p, nbf, fk, df, dn), 3, e, &
         txt(3), 'basis, a NaN vertex')
    call expect(peakmom_basis_builtin(3, vt, p, nbf, fk, df, dn), 2, e, &
         'family must be RWG or nxRWG', 'basis, family 3')
    call expect(peakmom_basis_builtin(2, [vt(1:6), vt(4:6)], p, nbf, fk, df, dn), 4, e, &
         txt(4), 'basis, a repeated vertex')

! Finished
    return
  end subroutine status_basis


!=========================================================================================
! peakmom_get_last_error: the length of the message whatever buflen, at most buflen - 1
! characters and a NUL written, nothing at buflen 0.

  subroutine last_error(o)
    implicit none

! Parameters
    type(peakmom_opts), intent(in) :: o

! Local variables
    character(len=*), parameter :: m = 'peakmom_eval_moments_pair: degenerate triangle'
    character(kind=c_char) :: buf(64, 4)
    integer :: n(4), i

    i = pair([vt(1:3), vt(1:3), vt(4:6)], vs, k, 0.0_dp, 1, 1, o, 0)
    buf = 'x'
    n = [peakmom_get_last_error(buf(:, 1), 64), peakmom_get_last_error(buf(:, 2), 10), &
         peakmom_get_last_error(buf(:, 3), 1), peakmom_get_last_error(buf(:, 4), 0)]
    call check(all(n.eq.len(m)) .and. all([(buf(i, 1).eq.m(i:i), i = 1, len(m))]) .and. &
         buf(len(m) + 1, 1).eq.c_null_char .and. all([(buf(i, 2).eq.m(i:i), i = 1, 9)]) &
         .and. buf(10, 2).eq.c_null_char .and. buf(11, 2).eq.'x' .and. &
         buf(1, 3).eq.c_null_char .and. buf(2, 3).eq.'x' .and. buf(1, 4).eq.'x', &
         'last error: its length, truncated to buflen - 1 and a NUL, nothing at buflen 0')

! Finished
    return
  end subroutine last_error


!=========================================================================================
! The status st of the call what against want and, when want is not 0, the last error of
! the thread against the message that starts with head and ends with tail; then the last
! error cleared, so that the next check reads the message of its own call.

  subroutine expect(st, want, head, tail, what)
    implicit none

! Parameters
    integer, value :: st, want
    character(len=*), intent(in) :: head, tail, what

! Local variables
    character(kind=c_char) :: buf(256)
    character(len=256) :: s
    integer :: n, i, l
    logical :: ok

    n = peakmom_get_last_error(buf, size(buf))
    s = ''
    do i = 1, min(n, len(s))
      s(i:i) = buf(i)
    end do
    l = len_trim(tail)
    ok = st.eq.want
    if (want.ne.0) ok = ok .and. n.ge.len(head) + l .and. n.le.len(s)
    if (ok .and. want.ne.0) ok = s(1:len(head)).eq.head .and. s(n - l + 1:n).eq.tail
    call check(ok, what//': status '//achar(48 + want))
    call lasterr_set('', 0)

! Finished
    return
  end subroutine expect


!=========================================================================================
! Status of peakmom_eval_moments_pair of the pair (xt, xs) at kr + i ki, order p, the
! families parts, the outputs of the bits of nul (A 1, B 2, C 4, D 8) null.

  integer function pair(xt, xs, kr, ki, p, parts, o, nul)
    implicit none

! Parameters
    real(c_double), intent(in) :: xt(9), xs(9)
    real(c_double), value :: kr, ki
    integer, value :: p, parts, nul
    type(peakmom_opts), intent(in) :: o

! Local variables
    complex(c_double_complex), target :: z(10, 10, 8)
    type(c_ptr) :: q(4)
    real(c_double) :: est
    integer :: l

    q = [c_loc(z(1, 1, 1)), c_loc(z(1, 1, 2)), c_loc(z(1, 1, 5)), c_loc(z(1, 1, 6))]
    do l = 1, 4
      if (btest(nul, l - 1)) q(l) = c_null_ptr
    end do
    pair = peakmom_eval_moments_pair(xt, xs, kr, ki, p, parts, o, q(1), q(2), q(3), &
         q(4), est)

! Finished
    return
  end function pair


!=========================================================================================
! Status of peakmom_eval_point_moments of the triangle x at kr + i ki, order p, at the n
! points y.

  integer function points(x, kr, ki, p, n, y, o)
    implicit none

! Parameters
    real(c_double), intent(in) :: x(9), y(3, *)
    real(c_double), value :: kr, ki
    integer, value :: p, n
    type(peakmom_opts), intent(in) :: o

! Local variables
    complex(c_double_complex) :: s(10, 3), sp(10, 3), gs(3, 10, 3)
    real(c_double) :: est

    points = peakmom_eval_point_moments(x, kr, ki, p, n, y, o, s, sp, gs, est)

! Finished
    return
  end function points


!=========================================================================================
! Status of peakmom_eval_pw_moments of the triangle x at kr + i ki, order p, in the n
! directions d.

  integer function waves(x, kr, ki, p, n, d, o)
    implicit none

! Parameters
    real(c_double), intent(in) :: x(9), d(3, *)
    real(c_double), value :: kr, ki
    integer, value :: p, n
    type(peakmom_opts), intent(in) :: o

! Local variables
    complex(c_double_complex) :: w(10, 3)
    real(c_double) :: est

    waves = peakmom_eval_pw_moments(x, kr, ki, p, n, d, o, w, est)

! Finished
    return
  end function waves


!=========================================================================================
! Status of peakmom_eval_tested_pair of the pair (xt, xs) at kr, family fam (the tables
! tab on both sides, or none) of order p and nbf functions, the operators ops, the
! outputs of the bits of nul (L 1, nL 2, K 4, nK 8, i4K 16, i4nK 32) null.

  integer function tested(xt, xs, kr, fam, p, nbf, ops, o, nul, tab)
    implicit none

! Parameters
    real(c_double), intent(in) :: xt(9), xs(9)
    real(c_double), value :: kr
    integer, value :: fam, p, nbf, ops, nul
    type(peakmom_opts), intent(in) :: o
    real(c_double), intent(in), target, optional :: tab(45)

! Local variables
    complex(c_double_complex), target :: z(4, 4, 4)
    real(c_double), target :: r(4, 4, 2)
    type(c_ptr) :: q(6), t(3)
    real(c_double) :: est
    integer :: l

    q = [c_loc(z(1, 1, 1)), c_loc(z(1, 1, 2)), c_loc(z(1, 1, 3)), c_loc(z(1, 1, 4)), &
         c_loc(r(1, 1, 1)), c_loc(r(1, 1, 2))]
    do l = 1, 6
      if (btest(nul, l - 1)) q(l) = c_null_ptr
    end do
    t = c_null_ptr
    if (present(tab)) t = [c_loc(tab(1)), c_loc(tab(28)), c_loc(tab(37))]
    tested = peakmom_eval_tested_pair(xt, xs, kr, 0.0_dp, fam, fam, p, nbf, nbf, t(1), &
         t(2), t(3), t(1), t(2), t(3), ops, o, q(1), q(2), q(3), q(4), q(5), q(6), est)

! Finished
    return
  end function tested


!=========================================================================================
! Status of peakmom_eval_tested_blocks of the three test triangles x and the ns source
! triangles y at k, RWG tested and family fam_s, the operators ops, sym, with est and
! the statuses st of the pairs.

  integer function blocks(x, ns, y, fam_s, ops, sym, o, est, st)
    implicit none

! Parameters
    real(c_double), intent(in) :: x(9, 3), y(9, *)
    integer, value :: ns, fam_s, ops, sym
    type(peakmom_opts), intent(in) :: o
    real(c_double), intent(out) :: est(*)
    integer(c_int), intent(out) :: st(*)

! Local variables
    complex(c_double_complex), target :: z(3, 3, 9, 4)
    real(c_double), target :: r(3, 3, 9, 2)

    st(1:9) = -1
    blocks = peakmom_eval_tested_blocks(3, x, ns, y, k, 0.0_dp, rwg, fam_s, 1, 3, 3, &
         c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, ops, &
         sym, o, c_loc(z(1, 1, 1, 1)), c_loc(z(1, 1, 1, 2)), c_loc(z(1, 1, 1, 3)), &
         c_loc(z(1, 1, 1, 4)), c_loc(r(1, 1, 1, 1)), c_loc(r(1, 1, 1, 2)), est, st)

! Finished
    return
  end function blocks


!=========================================================================================
! Five triangles within 5.3e-10 of the plane of t whose projections overlap it, four of
! them crossing the plane, at k = 2.4 (1.2.0: the first four overflow the stack in their
! piece pairs, the fifth runs 87 s), against A0 of the projections at tol 1e-12 and, over
! the overlap with y above or below x, J = int sign(n'.(y - x)) N_i N'_j and H = int
! |y - x| N_i N'_j: at tol 1e-6 and 1e-8, A within 10 tol of A0 - H/2 and C of -J/2 at
! status 0, or within 10 est at status 5 where the projection is at status 5 at that tol;
! at tol 1e-12, where H/2 is 250 to 1000 tol, A within 10 tol at status 0 or 10 est at
! status 5 of A0 - H/2 on the pairs whose A0 is status 0.  Turned, at tol 1e-8: the pairs
! turned by 1.1 rad about (3, -1, 2), rounded, with J of the exact heights of the rounded
! vertices (J of their double heights is up to 1.2e-6 off it, J of the unturned pairs
! 3.6e-7).

  subroutine coplanar_lifted(t, o)
    implicit none

! Parameters
    real(c_double), intent(in) :: t(9)
    type(peakmom_opts), intent(inout) :: o

! Local variables
    real(c_double), parameter :: s(9, 5) = reshape([ &
         1.6236176840070926e-1_dp, 8.52017790727547e-1_dp, 2.487100757146464e-10_dp, &
         4.7307090659503165e-1_dp, 2.7301300198018347e-1_dp, 1.8862251174181894e-11_dp, &
         6.652002301608091e-1_dp, 7.24171926240764e-1_dp, 9.015864761151759e-12_dp, &
         3.107395425335036e-1_dp, 6.90769465615918e-1_dp, 2.140854237066408e-10_dp, &
         1.2187137372887422e0_dp, 7.253135626596068e-1_dp, 6.78146590826614e-13_dp, &
         4.1730288303870505e-1_dp, -6.438770889626591e-2_dp, -3.182263272753136e-11_dp, &
         1.1298947443076952e0_dp, -1.5274605174806674e-1_dp, 2.1400682870398844e-12_dp, &
         1.1327626759861997e0_dp, 3.353172992303438e-2_dp, -1.3379469475254183e-12_dp, &
         4.529484087302907e-1_dp, 6.520715840461655e-1_dp, 2.002997962951586e-10_dp, &
         3.8166633390888943e-1_dp, 9.960452288447204e-1_dp, 1.9754175616624707e-13_dp, &
         3.10718596754566e-1_dp, 5.202278830720619e-1_dp, -1.798162414742764e-12_dp, &
         3.0623440590880074e-1_dp, -1.193375854196155e-1_dp, 4.912487600891889e-10_dp, &
         6.691120439364857e-1_dp, 2.9645978191712125e-1_dp, 3.6172988042741324e-12_dp, &
         9.012158557940146e-1_dp, 1.268970031791079e0_dp, -5.219981946530154e-10_dp, &
         3.885157064900718e-1_dp, 3.285905421628997e-1_dp, &
         -1.0055699115236048e-12_dp], [9, 5])
    real(c_double), parameter :: jh(3, 3, 2, 5) = reshape([ &
         3.8050082822992624e-3_dp, 1.8731245720370444e-3_dp, 1.2472120177000412e-2_dp, &
         8.676732284886766e-3_dp, 6.19839228968615e-3_dp, 2.050148838431902e-2_dp, &
         4.276918234265857e-3_dp, 4.7629271203739505e-3_dp, 2.194541439131533e-2_dp, &
         3.300640269579338e-13_dp, 1.2405515348797427e-13_dp, 1.051518274787004e-12_dp, &
         5.415544831554281e-13_dp, 2.858840212849065e-13_dp, 1.2880836027569958e-12_dp, &
         2.769482079954574e-13_dp, 2.1578331839010405e-13_dp, 1.3469011876290756e-12_dp, &
         -1.8023823443799703e-2_dp, -1.7171748477177486e-2_dp, &
         -4.3933082785005684e-2_dp, -4.266964199883155e-3_dp, -8.153173002774728e-3_dp, &
         -1.6053598790918486e-2_dp, -1.2804425434464157e-2_dp, &
         -1.2672326702963276e-2_dp, -2.3346259088695066e-2_dp, &
         1.8666893797777666e-12_dp, 1.4486774986565012e-12_dp, 5.211401830102224e-12_dp, &
         4.0952397425589836e-13_dp, 6.812058914507801e-13_dp, 1.5232572289029575e-12_dp, &
         1.1778476240831964e-12_dp, 1.1485999064176876e-12_dp, &
         1.9387208485109155e-12_dp, 3.114843140337122e-4_dp, 4.9096288827247874e-3_dp, &
         2.0831000299007074e-3_dp, 2.0490646721916885e-4_dp, 2.7862377116464263e-3_dp, &
         1.8138506817368543e-3_dp, 1.0341816175151617e-3_dp, 7.710608771477832e-3_dp, &
         6.416342870890478e-3_dp, 3.5911530087941233e-14_dp, 4.2614437107505277e-13_dp, &
         2.2482918144283213e-13_dp, 2.578138385696626e-14_dp, 2.805602458055212e-13_dp, &
         2.0875559276400555e-13_dp, 1.458458970956069e-13_dp, 8.445078521897742e-13_dp, &
         8.53638536122243e-13_dp, 1.3738491746269432e-3_dp, 2.975801902336418e-4_dp, &
         1.5390838273988399e-3_dp, 2.235502463031599e-3_dp, 4.6273357947152697e-4_dp, &
         2.2573307725837336e-3_dp, 3.0527502727177355e-3_dp, 9.307001529844426e-4_dp, &
         2.0425706675146434e-3_dp, 2.945791357445136e-13_dp, 7.652188746931897e-14_dp, &
         2.7547763936211357e-13_dp, 3.8007729180961335e-13_dp, &
         1.0169372604204325e-13_dp, 2.95051013742707e-13_dp, 8.212549548519692e-13_dp, &
         2.7821639703979755e-13_dp, 4.2912664067554353e-13_dp, -3.852285245471516e-3_dp, &
         -9.990000928846051e-3_dp, -1.3870441658765439e-2_dp, -1.2190757384979223e-3_dp, &
         -3.1689084740874596e-3_dp, -6.460034731791661e-3_dp, -6.34453998816796e-3_dp, &
         -9.004939013521377e-3_dp, -1.752492342577904e-2_dp, 1.8175466767456724e-13_dp, &
         6.280603217116011e-13_dp, 1.0302507972422487e-12_dp, 1.0303434671062782e-13_dp, &
         3.2721119643070214e-13_dp, 7.529630939951032e-13_dp, 3.44011331958405e-13_dp, &
         6.718112616644835e-13_dp, 1.5563615798253855e-12_dp], [3, 3, 2, 5])
    real(c_double), parameter :: tr(9) = [0.0_dp, 0.0_dp, 0.0_dp, &
         0.8048557576519919_dp, 0.35928382629421995_dp, 0.47235827666912217_dp, &
         -0.11152088744444444_dp, 0.6062676516148793_dp, 0.787402455081887_dp]
    real(c_double), parameter :: sr(9, 5) = reshape([-0.37495804729072985_dp, &
         0.47805919570508665_dp, 0.6190004262746386_dp, 0.21873238846397766_dp, &
         0.30445974729646835_dp, 0.39723114987358565_dp, 0.10562539643054215_dp, &
         0.5957408573001153_dp, 0.775146716134092_dp, -0.15984140756203125_dp, &
         0.4519339788562162_dp, 0.5864536819775368_dp, 0.5504464175510504_dp, &
         0.7951717066596443_dp, 1.0373300516072348_dp, 0.3740799593200771_dp, &
         0.1182111834103358_dp, 0.15613383169942016_dp, 1.0000504914681767_dp, &
         0.33070638789890294_dp, 0.43649259908490257_dp, 0.8918109247552255_dp, &
         0.4235018759565301_dp, 0.5564126998618714_dp, -0.022418257319186105_dp, &
         0.48396378170398074_dp, 0.6289960981034226_dp, -0.2839235844656381_dp, &
         0.6278032916881836_dp, 0.8142639089837205_dp, -0.0586491840760921_dp, &
         0.3679134115811837_dp, 0.4778944354987499_dp, 0.3172962403235592_dp, &
         0.051236394283779504_dp, 0.06869423872080864_dp, 0.36260257285237846_dp, &
         0.3864446265042329_dp, 0.504756628923334_dp, -0.027730272548859975_dp, &
         0.9489186051094008_dp, 1.2333934786514746_dp, 0.11769477316267056_dp, &
         0.3014593155447911_dp, 0.392665786681042_dp], [9, 5])
    real(c_double), parameter :: jr(3, 3, 5) = reshape([0.0038050082822992663_dp, &
         0.0018731245720370463_dp, 0.012472120177000416_dp, 0.00867673228488678_dp, &
         0.006198392289686158_dp, 0.020501488384319026_dp, 0.004276918234265859_dp, &
         0.0047629271203739505_dp, 0.021945414391315317_dp, -0.018023822702690383_dp, &
         -0.01717174852801318_dp, -0.04393308312536367_dp, -0.004266964374648212_dp, &
         -0.008153176664546409_dp, -0.016053601342014827_dp, -0.012804420452408967_dp, &
         -0.012672327122995963_dp, -0.023346261432805562_dp, 0.0003114843140337118_dp, &
         0.0049096288827247874_dp, 0.0020831000299007052_dp, 0.00020490646721916956_dp, &
         0.002786237711646435_dp, 0.0018138506817368591_dp, 0.0010341816175151607_dp, &
         0.007710608771477827_dp, 0.00641634287089047_dp, 0.0013738491794714088_dp, &
         0.0002975801902836237_dp, 0.0015390838353513967_dp, 0.0022355026287611316_dp, &
         0.000462733582038498_dp, 0.0022573310398715137_dp, 0.003052750273322397_dp, &
         0.0009307001529938119_dp, 0.0020425706684898_dp, -0.0038522884282638763_dp, &
         -0.009990007316716124_dp, -0.013870446951888998_dp, -0.0012190757576847058_dp, &
         -0.00316890851429132_dp, -0.0064600347645523285_dp, -0.006344541477449986_dp, &
         -0.0090049411221301_dp, -0.017524925460135045_dp], [3, 3, 5])
    real(c_double), parameter :: tols(4) = [1.0e-6_dp, 1.0e-8_dp, 1.0e-12_dp, 1.0e-8_dp]
    complex(c_double_complex), target :: x(3, 3, 8), a0(3, 3), y(3, 3)
    real(c_double) :: p(9), j(3, 3), est, ep, e(2)
    integer :: i, l, r, st, st0, sp, n0
    logical :: ok(3)

    ok = .true.
    n0 = 0
    do i = 1, 5
      p = s(:, i)
      p(3:9:3) = 0
      o%tol = 1.0e-12_dp
      st0 = peakmom_eval_moments_pair(t, p, 2.4_dp, 0.0_dp, 1, 1, o, c_loc(a0), &
           c_null_ptr, c_null_ptr, c_null_ptr, est)
      ok(1) = ok(1) .and. any(st0.eq.[0, 5]) .and. est.le.1.0e-8_dp
      n0 = n0 + merge(1, 0, st0.eq.0)
      a0 = a0 - jh(:, :, 2, i)/2
      do l = 1, 4
        if (l.eq.3 .and. st0.ne.0) cycle
        o%tol = tols(l)
        x = 1
        st = peakmom_eval_moments_pair(merge(tr, t, l.eq.4), merge(sr(:, i), s(:, i), &
             l.eq.4), 2.4_dp, 0.0_dp, 1, 15, o, c_loc(x(:, :, 1)), c_loc(x(:, :, 2)), &
             c_loc(x(:, :, 5)), c_loc(x(:, :, 6)), est)
        j = merge(jr(:, :, i), jh(:, :, 1, i), l.eq.4)
        e(1) = maxval(abs(x(:, :, 1) - a0))/maxval(abs(a0))
        e(2) = merge(0.0_dp, maxval(abs(x(:, :, 5) + j/2))/maxval(abs(j/2)), l.eq.3)
        sp = 5
        if (st.eq.5 .and. l.ne.3) sp = peakmom_eval_moments_pair(t, p, 2.4_dp, 0.0_dp, &
             1, 1, o, c_loc(y), c_null_ptr, c_null_ptr, c_null_ptr, ep)
        r = merge(1, l - 1, l.lt.3)
        ok(r) = ok(r) .and. (st.eq.0 .and. maxval(e).le.10*o%tol .or. st.eq.5 .and. &
             sp.eq.5 .and. maxval(e).le.10*est)
      end do
    end do
    call check(ok(1), 'five triangles within 5.3e-10 of the plane, tol 1e-6 and 1e-8: A &
         &of A0 - H/2, C of -J/2')
    call check(ok(2) .and. n0.ge.3, 'five triangles within 5.3e-10 of the plane, tol &
         &1e-12: A of A0 - H/2')
    call check(ok(3), 'five triangles within 5.3e-10 of the plane, turned, tol 1e-8: A &
         &of A0 - H/2, C of -J/2')

! Finished
    return
  end subroutine coplanar_lifted


!=========================================================================================
! B37: fixed_order -1 on pairs outside the calibrated routes and angles (manual,
! Calibrated mode) as honest as order 0.  T the unit right triangle at k 2.4; partners: u
! overlapping T in its plane, u lifted by 1.25e-6 and 5e-6, u turned by 0.1 and 1 rad
! about its vertex on T's face, w at T's vertex over T turned out of T's plane by 1e-6 to
! 0.05 rad, a partner on T's edge along x at 0.05 rad from T, and a partner at T's vertex
! whose second vertex, 3e-10 from it, is 1e-10 above T (in contact, at 19.5 degrees).
! At tol 1e-4: status 5, or status 0 where order 0 is, A, B and D within 10 tol of it.

  subroutine trusted_outside(o)
    implicit none

! Parameters
    type(peakmom_opts), intent(inout) :: o

! Local variables
    real(c_double), parameter :: t(9) = [0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, &
         0.0_dp, 1.0_dp, 0.0_dp]
    real(c_double), parameter :: u(3, 3) = reshape([0.2_dp, 0.1_dp, 0.0_dp, 0.9_dp, &
         0.3_dp, 0.0_dp, 0.4_dp, 0.7_dp, 0.0_dp], [3, 3])
    real(c_double), parameter :: w(3, 3) = reshape([0.0_dp, 0.0_dp, 0.0_dp, 0.8_dp, &
         0.2_dp, 0.0_dp, 0.3_dp, 0.5_dp, 0.0_dp], [3, 3])
    real(c_double), parameter :: h(9) = [0.0_dp, 1.25e-6_dp, 5.0e-6_dp, 0.1_dp, 1.0_dp, &
         1.0e-6_dp, 1.0e-3_dp, 0.05_dp, 0.05_dp]
    complex(c_double_complex), target :: x(3, 3, 7, 0:1)
    real(c_double) :: s(3, 3), est(0:1), e
    integer(c_int) :: st(0:1)
    integer :: i, j
    logical :: good

    good = .true.
    o%tol = 1.0e-4_dp
    do i = 1, 10
      if (i.le.3) then
        s = u
        s(3, :) = h(i)
      else if (i.le.5) then
        s = u(:, [1, 1, 1]) + turn(u - u(:, [1, 1, 1]), [0.0_dp, 1.0_dp, 0.0_dp], h(i))
      else if (i.le.8) then
        s = turn(w, [cos(1.75_dp), sin(1.75_dp), 0.0_dp], h(i))
      else if (i.le.9) then
        s = reshape([0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.3_dp, &
             0.9_dp*cos(h(i)), 0.9_dp*sin(h(i))], [3, 3])
      else
        s = reshape([0.0_dp, 0.0_dp, 0.0_dp, 2.0e-10_dp, 2.0e-10_dp, 1.0e-10_dp, &
             0.3_dp, 0.6_dp, 0.9_dp], [3, 3])
      end if
      do j = 0, 1
        o%fixed_order = -j
        st(j) = peakmom_eval_moments_pair(t, reshape(s, [9]), 2.4_dp, 0.0_dp, 1, 11, o, &
             c_loc(x(1, 1, 1, j)), c_loc(x(1, 1, 2, j)), c_null_ptr, &
             c_loc(x(1, 1, 5, j)), est(j))
      end do
      e = max(maxval(abs(x(:, :, 1, 1) - x(:, :, 1, 0)))/maxval(abs(x(:, :, 1, 0))), &
           maxval(abs(x(:, :, 2:4, 1) - x(:, :, 2:4, 0)))/maxval(abs(x(:, :, 2:4, 0))), &
           maxval(abs(x(:, :, 5:7, 1) - x(:, :, 5:7, 0)))/maxval(abs(x(:, :, 5:7, 0))))
      good = good .and. (st(1).eq.5 .or. st(1).eq.0 .and. st(0).eq.0 .and. &
           e.le.10*o%tol)
    end do
    call check(good, 'fixed_order -1 outside the calibrated routes and angles: overlap, &
         &lifts, contacts, lifts and a contact at a shared vertex, a fold at an edge as &
         &honest as order 0')

! Finished
    return
  end subroutine trusted_outside


!=========================================================================================
! The points v turned by th about the unit axis a through the origin.

  pure function turn(v, a, th)
    implicit none

! Parameters
    real(c_double), intent(in) :: v(3, 3), a(3), th
    real(c_double) :: turn(3, 3)

! Local variables
    integer :: j

    do j = 1, 3
      turn(:, j) = v(:, j)*cos(th) + [a(2)*v(3, j) - a(3)*v(2, j), a(3)*v(1, j) - &
           a(1)*v(3, j), a(1)*v(2, j) - a(2)*v(1, j)]*sin(th) + &
           a*dot_product(a, v(:, j))*(1.0_dp - cos(th))
    end do

! Finished
    return
  end function turn

!=========================================================================================
! The small triangle facing an edge of t at gap/d 0.24 + j ulp, j = -6, -2, 2, 6 (2: the
! stress.py far pair), k d 0.3, order 2, tol 1e-10 and 1e-12: A within tol at status 0 or
! 10 est at status 5 of reference.py at gap/d 0.24, converged to 1e-14 (on 3a116c8 A is
! 1.0e-9 to 1.2e-9 off at both tol on every library, at status 0 up to 11 tol and at
! status 5 up to 25 est, B32; at the other j up to 2e-10).

  subroutine near_plateau(t, o)
    implicit none

! Parameters
    real(c_double), intent(in) :: t(9)
    type(peakmom_opts), intent(inout) :: o

! Local variables
    real(c_double), parameter :: h = 0.017320508075688773_dp, r(72) = [ &
         6.994800094263642e-10_dp, 8.921049398444894e-13_dp, -7.247793514938979e-10_dp, &
         -4.4780162252115614e-13_dp, 2.892968643286346e-10_dp, &
         -4.4178345976054577e-13_dp, -2.196883393727413e-09_dp, &
         -3.989302598698989e-12_dp, -1.1189978420783033e-09_dp, &
         -2.2051059284828942e-12_dp, -3.0201101231540107e-09_dp, &
         -2.2097952544987484e-12_dp, -7.247793514936799e-10_dp, &
         -4.4780162251346393e-13_dp, 6.994800094265233e-10_dp, 8.921049398404834e-13_dp, &
         2.8929686432807536e-10_dp, -4.41783459765943e-13_dp, -1.118997842073307e-09_dp, &
         -2.2051059275815662e-12_dp, -2.196883393722301e-09_dp, &
         -3.989302597773177e-12_dp, -3.020110123147057e-09_dp, &
         -2.2097952535796603e-12_dp, 2.6760738146690332e-11_dp, &
         -4.4433552636999946e-13_dp, 2.6760738146723448e-11_dp, &
         -4.443355263659517e-13_dp, -5.837614877240219e-10_dp, 8.836846895875235e-13_dp, &
         3.3356930089041437e-09_dp, 6.135176478513285e-12_dp, 3.335693008904064e-09_dp, &
         6.1351764785007335e-12_dp, 6.091144657408047e-09_dp, 4.360158165844906e-12_dp, &
         3.8708506315926376e-08_dp, 8.830550814169514e-11_dp, 4.064496189462333e-08_dp, &
         9.009209370737198e-11_dp, -1.195798614645911e-07_dp, -3.266672571346269e-10_dp, &
         1.1046053322108985e-06_dp, 1.9769583251061698e-07_dp, &
         1.1031416636708875e-06_dp, 1.976934534920726e-07_dp, 1.521609262612227e-06_dp, &
         1.982499671178052e-07_dp, 4.06449618946243e-08_dp, 9.009209370746452e-11_dp, &
         3.870850631592458e-08_dp, 8.830550814168748e-11_dp, -1.1957986146459208e-07_dp, &
         -3.2666725713459343e-10_dp, 1.10314166367088e-06_dp, 1.976934534920712e-07_dp, &
         1.104605332210895e-06_dp, 1.9769583251061483e-07_dp, 1.5216092626122237e-06_dp, &
         1.9824996711780373e-07_dp, 3.961550810804808e-08_dp, 9.008740543378175e-11_dp, &
         3.9615508108047044e-08_dp, 9.008740543380202e-11_dp, &
         -1.1842817893198141e-07_dp, -3.2843445811874446e-10_dp, &
         1.097272700459645e-06_dp, 1.9768233341033616e-07_dp, 1.0972727004596409e-06_dp, &
         1.9768233341033635e-07_dp, 1.5095988208671507e-06_dp, &
         1.9824120729730525e-07_dp]
    complex(c_double_complex), parameter :: a0(6, 6) = reshape(cmplx(r(1:71:2), &
         r(2:72:2), c_double_complex), [6, 6])
    complex(c_double_complex), target :: a(6, 6)
    real(c_double) :: g, est, e
    integer :: i, j, st
    logical :: ok

    ok = .true.
    do i = -6, 6, 4
      g = 0.24_dp + i*2.0_dp**(-55)
      do j = 1, 2
        o%tol = merge(1.0e-10_dp, 1.0e-12_dp, j.eq.1)
        st = peakmom_eval_moments_pair(t, [0.49_dp, -(g + h), 0.0_dp, 0.51_dp, -(g + h), &
             0.0_dp, 0.5_dp, -g, 0.0_dp], 0.3_dp, 0.0_dp, 2, 1, o, c_loc(a), c_null_ptr, &
             c_null_ptr, c_null_ptr, est)
        e = maxval(abs(a - a0))/maxval(abs(a0))
        ok = ok .and. (st.eq.0 .and. e.le.o%tol .or. st.eq.5 .and. e.le.10*est)
      end do
    end do
    call check(ok, 'small triangle facing an edge at gap/d 0.24 + j ulp, j = -6, -2, 2, &
         &6: A within tol at status 0, 10 est at status 5')

! Finished
    return
  end subroutine near_plateau

end program test_contract
