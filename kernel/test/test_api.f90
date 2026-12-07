! C ABI: version, statuses of the three entries on each input error, order range, and
! entry results equal to the kernel at the default order.  Runs the checks named on the
! command line.

program test_api
! Constants
  use, intrinsic :: iso_c_binding, only: c_double, c_double_complex, c_int, c_loc, &
       c_null_ptr
  use pm_kinds, only: dp
! Interfaces
  use pm_api, only: peakmom_version, peakmom_eval_tested_pair, &
       peakmom_eval_point_moments, peakmom_eval_pw_moment
  use test_shim, only: peakmom_opts, &
       peakmom_eval_tested_pair_shim => peakmom_eval_tested_pair, &
       peakmom_eval_point_moments_shim => peakmom_eval_point_moments, &
       peakmom_eval_pw_moments
  use test_common, only: vt, vs, partner, check, run_checks

  implicit none

  call run_checks(one)

contains

!=========================================================================================
! The check called name.

  subroutine one(name, o)
    implicit none

! Parameters
    character(len=*), intent(in) :: name
    type(peakmom_opts), intent(inout) :: o

    select case (name)
    case ('version')
      call version()
    case ('status_tested_pair')
      call status_pair()
    case ('status_points')
      call status_points()
    case ('status_plane_wave')
      call status_pw()
    case ('kernel_far', 'kernel_near', 'kernel_edge', 'kernel_piercing')
      call same_as_kernel(partner(name(8:)), o)
    case ('kernel_points')
      call same_points(o)
    case default
      call check(.false., 'unknown check '//name)
    end select

! Finished
    return
  end subroutine one


!=========================================================================================
! Version 2.x.

  subroutine version()
    implicit none

! Local variables
    integer(c_int) :: v(3)

    call check(peakmom_version(v(1), v(2), v(3)).eq.0 .and. v(1).eq.2, 'version 2')

! Finished
    return
  end subroutine version


!=========================================================================================
! Tested pair: each bad input gives its status.

  subroutine status_pair()
    implicit none

! Local variables
    complex(c_double_complex), target :: z(3, 3)
    real(c_double), target :: r(3, 3), w(9), fk(3, 3, 3), df(3, 3)

    w = vt
    fk = 0
    df = 0
    call check(pair(vt, vs, 1, 1, 1, 3, 15, 0).eq.0, 'ok')
    call check(pair(vt, vs, 1, 1, 2, 3, 1, 0).eq.2, 'p = 2 RWG')
    call check(pair(vt, vs, 1, 1, 4, 3, 1, 0).eq.2, 'p = 4')
    call check(pair(vt, vs, 1, 1, 1, 3, 0, 0).eq.2, 'ops 0')
    call check(pair(vt, vs, 1, 1, 1, 3, 16, 0).eq.2, 'ops 16')
    call check(pair(vt, vs, 1, 1, 1, 3, 1, -1).eq.2, 'order -1')
    call check(pair(vt, vs, 1, 1, 1, 3, 1, 65).eq.2, 'order 65')
    call check(pair(vt, vs, 3, 1, 1, 3, 1, 0).eq.2, 'family 3')
    call check(pair(vt, vs, 0, 1, 1, 21, 1, 0).eq.2, 'nbf 21')
    w(4:6) = w(1:3)
    call check(pair(w, vs, 1, 1, 1, 3, 1, 0).eq.4, 'degenerate')
    w = vt
    w(5) = inf()
    call check(pair(w, vs, 1, 1, 1, 3, 1, 0).eq.3, 'nonfinite vertex')
    call check(peakmom_eval_tested_pair(vt, vs, 3.0_dp, inf(), 1, 1, 1, 3, 3, &
         c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 1, 0, &
         c_loc(z), c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr).eq.3, &
         'nonfinite k')
    call check(peakmom_eval_tested_pair(vt, vs, 3.0_dp, 0.0_dp, 1, 1, 1, 3, 3, &
         c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 1, 0, &
         c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr).eq.1, &
         'null zl')
    call check(peakmom_eval_tested_pair(vt, vs, 3.0_dp, 0.0_dp, 1, 1, 1, 3, 3, &
         c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 4, 0, &
         c_null_ptr, c_null_ptr, c_loc(z), c_null_ptr, c_null_ptr, c_null_ptr).eq.1, &
         'null i4k')
    call check(peakmom_eval_tested_pair(vt, vs, 3.0_dp, 0.0_dp, 0, 1, 1, 3, 3, &
         c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 1, 0, &
         c_loc(z), c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr).eq.1, &
         'null test tables')
    call check(peakmom_eval_tested_pair(vt, vs, 3.0_dp, 0.0_dp, 1, 0, 1, 3, 3, &
         c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 1, 0, &
         c_loc(z), c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr).eq.1, &
         'null source tables')
    ! Caller tables with a normal component: not tangential.
    fk(3, :, :) = 1
    call check(peakmom_eval_tested_pair(vt, vs, 3.0_dp, 0.0_dp, 0, 1, 1, 3, 3, &
         c_loc(fk), c_loc(df), c_loc(df), c_null_ptr, c_null_ptr, c_null_ptr, 1, 0, &
         c_loc(z), c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr).eq.2, &
         'normal tables')
    call check(peakmom_eval_tested_pair(vt, vs, 0.0_dp, 0.0_dp, 1, 1, 1, 3, 3, &
         c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 1, 0, &
         c_loc(z), c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr).eq.2, &
         'L at k = 0')
    call check(peakmom_eval_tested_pair(vt, vs, 0.0_dp, 0.0_dp, 1, 1, 1, 3, 3, &
         c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 4, 0, &
         c_null_ptr, c_null_ptr, c_loc(z), c_null_ptr, c_loc(r), c_null_ptr).eq.0, &
         'K at k = 0')
    call check(pair(vt, partner('overlap'), 1, 1, 1, 3, 15, 0).eq.0, 'overlap')

! Finished
    return
  end subroutine status_pair


!=========================================================================================
! Status of the RWG pair v, w at k = 3, all ops.

  integer function pair(v, w, ft, fs, p, nbf, ops, order)
    implicit none

! Parameters
    real(c_double), intent(in) :: v(9), w(9)
    integer, value :: ft, fs, p, nbf, ops, order

! Local variables
    complex(c_double_complex), target :: z(4, 20, 20)
    real(c_double), target :: r(2, 20, 20)

    pair = peakmom_eval_tested_pair(v, w, 3.0_dp, 0.0_dp, ft, fs, p, nbf, nbf, &
         c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, ops, &
         order, c_loc(z(1, 1, 1)), c_loc(z(2, 1, 1)), c_loc(z(3, 1, 1)), &
         c_loc(z(4, 1, 1)), c_loc(r(1, 1, 1)), c_loc(r(2, 1, 1)))

! Finished
    return
  end function pair


!=========================================================================================
! Point moments: each bad input gives its status.

  subroutine status_points()
    implicit none

! Local variables
    complex(c_double_complex) :: s(10, 2), sp(10, 2), gs(3, 10, 2)
    real(c_double) :: x(3, 2), w(9)

    x(:, 1) = [0.5_dp, 0.5_dp, 1.0_dp]
    x(:, 2) = [2.0_dp, 0.0_dp, 0.0_dp]
    w = vt
    call check(peakmom_eval_point_moments(vt, 3.0_dp, 0.0_dp, 3, 2, x, 0, s, sp, gs) &
         .eq.0, 'ok')
    call check(peakmom_eval_point_moments(vt, 3.0_dp, 0.0_dp, 0, 2, x, 0, s, sp, gs) &
         .eq.2, 'p = 0')
    call check(peakmom_eval_point_moments(vt, 3.0_dp, 0.0_dp, 1, 0, x, 0, s, sp, gs) &
         .eq.2, 'npts 0')
    call check(peakmom_eval_point_moments(vt, 3.0_dp, 0.0_dp, 1, 2, x, 65, s, sp, gs) &
         .eq.2, 'order 65')
    call check(peakmom_eval_point_moments(vt, 3.0_dp, 0.0_dp, 1, 2, x, 0, s, sp) &
         .eq.1, 'null gs')
    x(1, 2) = inf()
    call check(peakmom_eval_point_moments(vt, 3.0_dp, 0.0_dp, 1, 2, x, 0, s, sp, gs) &
         .eq.3, 'nonfinite point')
    w(7:9) = w(1:3)
    call check(peakmom_eval_point_moments(w, 3.0_dp, 0.0_dp, 1, 1, x, 0, s, sp, gs) &
         .eq.4, 'degenerate')

! Finished
    return
  end subroutine status_points


!=========================================================================================
! Plane-wave moment: each bad input gives its status; value against the shim.

  subroutine status_pw()
    implicit none

! Local variables
    complex(c_double_complex) :: q(10), q0(10, 1)
    type(peakmom_opts) :: o
    real(c_double) :: d(3), e
    integer :: st

    d = [0.6_dp, 0.0_dp, 0.8_dp]
    call check(peakmom_eval_pw_moment(vt, 3.0_dp, 0.0_dp, 3, d, 0, q).eq.0, 'ok')
    o = peakmom_opts(1.0e-8_dp, 0.25_dp, 0.0_dp, 0, 0)
    st = peakmom_eval_pw_moments(vt, 3.0_dp, 0.0_dp, 3, 1, d, o, q0, e)
    call check(maxval(abs(q - q0(:, 1))).eq.0, 'pw equals kernel')
    call check(peakmom_eval_pw_moment(vt, 3.0_dp, 0.0_dp, 4, d, 0, q).eq.2, 'p = 4')
    call check(peakmom_eval_pw_moment(vt, 3.0_dp, 0.0_dp, 1, d, -1, q).eq.2, 'order -1')
    call check(peakmom_eval_pw_moment(vt, 3.0_dp, 0.0_dp, 1, d, 0).eq.1, 'null pmom')
    call check(peakmom_eval_pw_moment(vt, 3.0_dp, 0.0_dp, 1, 2*d, 0, q).eq.2, &
         'not unit')

! Finished
    return
  end subroutine status_pw


!=========================================================================================
! C entry equals the kernel (shim, frozen orders) on pair vt, w: all ops, k = 2 - 0.4i.

  subroutine same_as_kernel(w, o0)
    implicit none

! Parameters
    real(c_double), intent(in) :: w(9)
    type(peakmom_opts), intent(in) :: o0

! Local variables
    type(peakmom_opts) :: o
    complex(c_double_complex), target :: z(3, 3, 4), z0(3, 3, 4)
    real(c_double), target :: r(3, 3, 2), r0(3, 3, 2)
    real(c_double) :: e
    integer :: st, st0

    o = o0
    o%fixed_order = -1
    st = peakmom_eval_tested_pair(vt, w, 2.0_dp, -0.4_dp, 1, 1, 1, 3, 3, c_null_ptr, &
         c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 15, 0, &
         c_loc(z(1, 1, 1)), c_loc(z(1, 1, 2)), c_loc(z(1, 1, 3)), c_loc(z(1, 1, 4)), &
         c_loc(r(1, 1, 1)), c_loc(r(1, 1, 2)))
    st0 = peakmom_eval_tested_pair_shim(vt, w, 2.0_dp, -0.4_dp, 1, 1, 1, 3, 3, &
         c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 15, o, &
         c_loc(z0(1, 1, 1)), c_loc(z0(1, 1, 2)), c_loc(z0(1, 1, 3)), c_loc(z0(1, 1, 4)), &
         c_loc(r0(1, 1, 1)), c_loc(r0(1, 1, 2)), e)
    call check(st.eq.0 .and. (st0.eq.0 .or. st0.eq.5), 'statuses')
    call check(all(z.eq.z0) .and. all(r.eq.r0), 'blocks equal')

! Finished
    return
  end subroutine same_as_kernel


!=========================================================================================
! Point entry equals the kernel at default options.

  subroutine same_points(o0)
    implicit none

! Parameters
    type(peakmom_opts), intent(in) :: o0

! Local variables
    type(peakmom_opts) :: o
    complex(c_double_complex) :: s(3, 2), sp(3, 2), gs(3, 3, 2)
    complex(c_double_complex) :: s0(3, 2), sp0(3, 2), gs0(3, 3, 2)
    real(c_double) :: x(3, 2), e
    integer :: st, st0

    o = o0
    o%fixed_order = -1
    x(:, 1) = [0.5_dp, 0.3_dp, 0.4_dp]
    x(:, 2) = [3.0_dp, -1.0_dp, 2.0_dp]
    st = peakmom_eval_point_moments(vt, 2.0_dp, -0.4_dp, 1, 2, x, 0, s, sp, gs)
    st0 = peakmom_eval_point_moments_shim(vt, 2.0_dp, -0.4_dp, 1, 2, x, o, s0, sp0, gs0, &
         e)
    call check(st.eq.0 .and. (st0.eq.0 .or. st0.eq.5), 'statuses')
    call check(all(s.eq.s0) .and. all(sp.eq.sp0) .and. all(gs.eq.gs0), 'equal')

! Finished
    return
  end subroutine same_points

!=========================================================================================
! +Infinity at run time.

  real(dp) function inf()
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_positive_inf
    implicit none

    inf = ieee_value(1.0_dp, ieee_positive_inf)

! Finished
    return
  end function inf

end program test_api
