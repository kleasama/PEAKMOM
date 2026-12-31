! C ABI: statuses of the three entries on each input error (a tested pair then writes no
! block), order range, kd limit, tables off the plane, entry results
! equal to the kernel at the default order and at a forced one, fast preset (version:
! test_c.c).  Runs the checks named on the command line.

program test_api
! Constants
  use, intrinsic :: iso_c_binding, only: c_double, c_double_complex, c_loc, c_null_ptr, &
       c_ptr
  use pm_kinds, only: dp
! Interfaces
  use pm_api, only: peakmom_eval_tested_pair, peakmom_eval_point_moments, &
       peakmom_eval_pw_moments
  use pm_geom, only: tri_diam, tri_radius, cross3
  use pm_moments, only: pm_mom_point, pm_mom_pw
  use pm_compose, only: pm_family, pm_family_rwg, pm_tested_pair
  use pm_orders, only: pm_opts, far_degree, route_order, touch_order, route_near, &
       route_rem, route_nedge, r_far_edge
  use test_common, only: check, check_eq, vt, vs, partner, blocks, run_checks

  implicit none

  call run_checks(one)

contains

!=========================================================================================
! The check called name.

  subroutine one(name)
    implicit none

! Parameters
    character(len=*), intent(in) :: name

    select case (name)
    case ('status')
      call status_pair()
      call status_points()
      call status_pw()
    case ('kernel')
      call same_as_kernel(partner('edge'))
      call same_as_kernel(partner('near'))
      call same_as_kernel(partner('far'))
      call same_points()
    case ('nan')
      call nan_input()
    case ('fast_preset')
      call fast_preset()
    case default
      call check(.false., 'unknown check '//name)
    end select

! Finished
    return
  end subroutine one


!=========================================================================================
! Tested pair: each bad input gives its status and leaves the blocks as they were.

  subroutine status_pair()
    implicit none

! Local variables
    complex(c_double_complex), target :: z(3, 3), y(3, 3)
    real(c_double), target :: r(3, 3), w(9), fk(3, 3, 3), df(3, 3)
    real(c_double) :: off(3)
    type(c_ptr) :: nul
    integer :: i, j

    nul = c_null_ptr
    z = 7
    w = vt
    fk = 0
    df = 0
    call check_eq(pair(vt, vs, 1, 1, 1, 3, 15, 0), 0, 'ok')
    call check_eq(pair(vt, vs, 1, 1, 2, 3, 1, 0), 2, 'p = 2 RWG')
    call check_eq(pair(vt, vs, 1, 1, 4, 3, 1, 0), 2, 'p = 4')
    call check_eq(pair(vt, vs, 1, 1, 1, 3, 0, 0), 2, 'ops 0')
    call check_eq(pair(vt, vs, 1, 1, 1, 3, 16, 0), 2, 'ops 16')
    call check_eq(pair(vt, vs, 1, 1, 1, 3, 1, -2), 2, 'order -2')
    call check_eq(pair(vt, vs, 1, 1, 1, 3, 1, 33), 2, 'order 33')
    call check_eq(pair(vt, vs, 4, 1, 1, 3, 1, 0), 2, 'family 4')
    call check_eq(pair(vt, vs, 0, 1, 1, 21, 1, 0), 2, 'nbf 21')
    w(4:6) = w(1:3)
    call check_eq(pair(w, vs, 1, 1, 1, 3, 1, 0), 4, 'degenerate')
    w = vt
    w(5) = inf()
    call check_eq(pair(w, vs, 1, 1, 1, 3, 1, 0), 3, 'nonfinite vertex')
    call check_eq(pair_entry(vs, 3.0_dp, inf(), 1, 1, 1, c_loc(z), nul, nul), 3, &
         'nonfinite k')
    call check_eq(pair_entry(vs, 3.0_dp, 0.0_dp, 1, 1, 1, nul, nul, nul), 1, 'null zl')
    call check_eq(pair_entry(vs, 3.0_dp, 0.0_dp, 1, 1, 4, nul, c_loc(z), nul), 1, &
         'null i4k')
    call check_eq(pair_entry(vs, 3.0_dp, 0.0_dp, 0, 1, 1, c_loc(z), nul, nul), 1, &
         'null test tables')
    call check_eq(pair_entry(vs, 3.0_dp, 0.0_dp, 1, 0, 1, c_loc(z), nul, nul), 1, &
         'null source tables')
    ! Caller tables with a normal component: not tangential.
    fk(3, :, :) = 1
    call check_eq(pair_entry(vs, 3.0_dp, 0.0_dp, 0, 1, 1, c_loc(z), nul, nul, c_loc(fk), &
         c_loc(df)), 2, 'normal tables')
    ! Tables 1e-4 off the plane are not tangential, 1e-12 off are.
    off = [vt(4:6) - vt(1:3)]
    fk = spread(spread(off + 1.0e-4_dp*normal(), 2, 3), 3, 3)
    call check_eq(pair_entry(vs, 3.0_dp, 0.0_dp, 0, 1, 1, c_loc(z), nul, nul, c_loc(fk), &
         c_loc(df)), 2, 'tables 1e-4 off the plane')
    fk = spread(spread(off + 1.0e-12_dp*normal(), 2, 3), 3, 3)
    call check_eq(pair_entry(vs, 3.0_dp, 0.0_dp, 0, 1, 1, c_loc(y), nul, nul, c_loc(fk), &
         c_loc(df)), 0, 'tables 1e-12 off the plane')
    call check_eq(pair_entry(vs, 0.0_dp, 0.0_dp, 1, 1, 1, c_loc(z), nul, nul), 2, &
         'L at k = 0')
    call check_eq(pair_entry(vs, 0.0_dp, 0.0_dp, 1, 1, 4, nul, c_loc(y), c_loc(r)), 0, &
         'K at k = 0')
    call check_eq(pair(vt, partner('near'), 1, 1, 1, 3, 15, 32), 0, 'near, order 32')
    fk = 0
    fk(1, 1, 1) = inf()
    call check_eq(pair_entry(vs, 3.0_dp, 0.0_dp, 0, 1, 1, c_loc(z), nul, nul, c_loc(fk), &
         c_loc(df)), 3, 'nonfinite tables')
    w = vt + [((200.0_dp, i = 1, 3), j = 1, 3)]
    call check_eq(pair_entry(w, 1.0_dp, -10.0_dp, 1, 1, 1, c_loc(z), nul, nul), 3, &
         'overflow')
    call check(all(abs(z - 7).le.0), 'no block written on an error')

! Finished
    return
  end subroutine status_pair


!=========================================================================================
! Status of the pair (vt, w), k = kr + i ki, families ft, fs, order-1 functions, ops;
! outputs L, K, i4K; test tables tk = fk, td = df = dn.

  integer function pair_entry(w, kr, ki, ft, fs, ops, zl, zk, r4, tk, td)
    implicit none

! Parameters
    real(c_double), intent(in) :: w(9)
    real(c_double), value :: kr, ki
    integer, value :: ft, fs, ops
    type(c_ptr), value :: zl, zk, r4
    type(c_ptr), intent(in), optional :: tk, td

! Local variables
    type(c_ptr) :: t(3), nul

    nul = c_null_ptr
    t = nul
    if (present(tk)) t = [tk, td, td]
    pair_entry = peakmom_eval_tested_pair(vt, w, kr, ki, ft, fs, 1, 3, 3, t(1), t(2), &
         t(3), nul, nul, nul, ops, 0, zl, nul, zk, nul, r4, nul)

! Finished
    return
  end function pair_entry


!=========================================================================================
! Status of the RWG pair v, w at k = 3, all ops; -1 if an error writes a block.

  integer function pair(v, w, ft, fs, p, nbf, ops, order)
    implicit none

! Parameters
    real(c_double), intent(in) :: v(9), w(9)
    integer, value :: ft, fs, p, nbf, ops, order

! Local variables
    complex(c_double_complex), target :: z(4, 20, 20)
    real(c_double), target :: r(2, 20, 20)

    z = 7
    r = 7
    pair = peakmom_eval_tested_pair(v, w, 3.0_dp, 0.0_dp, ft, fs, p, nbf, nbf, &
         c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, ops, &
         order, c_loc(z(1, 1, 1)), c_loc(z(2, 1, 1)), c_loc(z(3, 1, 1)), &
         c_loc(z(4, 1, 1)), c_loc(r(1, 1, 1)), c_loc(r(2, 1, 1)))
    if (pair.ne.0 .and. .not.(all(abs(z - 7).le.0) .and. all(abs(r - 7).le.0))) pair = -1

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
    call check_eq(peakmom_eval_point_moments(vt, 3.0_dp, 0.0_dp, 3, 2, x, 0, s, sp, gs), &
         0, 'ok')
    call check_eq(peakmom_eval_point_moments(vt, 3.0_dp, 0.0_dp, 0, 2, x, 0, s, sp, gs), &
         2, 'p = 0')
    call check_eq(peakmom_eval_point_moments(vt, 3.0_dp, 0.0_dp, 1, 0, x, 0, s, sp, gs), &
         2, 'npts 0')
    call check_eq(peakmom_eval_point_moments(vt, 3.0_dp, 0.0_dp, 1, 2, x, 65, s, sp, &
         gs), 2, 'order 65')
    call check_eq(peakmom_eval_point_moments(vt, 1.0e9_dp, 0.0_dp, 1, 2, x, 0, s, sp, &
         gs), 2, 'k diam above 1e8')
    call check_eq(peakmom_eval_point_moments(vt, 3.0_dp, 0.0_dp, 1, 2, x, 0, s, sp), 1, &
         'null gs')
    x(1, 2) = inf()
    call check_eq(peakmom_eval_point_moments(vt, 3.0_dp, 0.0_dp, 1, 2, x, 0, s, sp, gs), &
         3, 'nonfinite point')
    x(:, 2) = [200.0_dp, 0.0_dp, 0.0_dp]
    call check_eq(peakmom_eval_point_moments(vt, 1.0_dp, -10.0_dp, 1, 2, x, 0, s, sp, &
         gs), 3, 'overflow')
    w(7:9) = w(1:3)
    call check_eq(peakmom_eval_point_moments(w, 3.0_dp, 0.0_dp, 1, 1, x, 0, s, sp, gs), &
         4, 'degenerate')

! Finished
    return
  end subroutine status_points


!=========================================================================================
! Plane-wave moments: each bad input gives its status; value against the kernel; 70
! directions in one call (two lane blocks) equal 70 calls of one direction.

  subroutine status_pw()
    implicit none

! Local variables
    integer, parameter :: nd = 70
    complex(c_double_complex) :: q(10), q0(10, 1), qb(10, nd), qs(10, nd)
    real(c_double) :: d(3), db(3, nd)
    integer :: st, i
    logical :: good

    d = [0.6_dp, 0.0_dp, 0.8_dp]
    q = 1
    call check_eq(peakmom_eval_pw_moments(vt, 3.0_dp, 0.0_dp, 3, 1, d, 0, q), 0, 'ok')
    q0 = 2
    call pm_mom_pw(reshape(vt, [3, 3]), 3, (3.0_dp, 0.0_dp), reshape(d, [3, 1]), &
         pm_opts(), q0, st)
    call check(st.eq.0 .and. all(q.eq.q0(:, 1)), 'pw equals kernel')
    good = .true.
    do i = 1, nd
      db(:, i) = [cos(0.3_dp*i)*sin(0.7_dp*i), sin(0.3_dp*i)*sin(0.7_dp*i), cos(0.7_dp*i)]
      st = peakmom_eval_pw_moments(vt, 3.0_dp, 0.5_dp, 3, 1, db(:, i), 0, qs(:, i))
      good = good .and. st.eq.0
    end do
    st = peakmom_eval_pw_moments(vt, 3.0_dp, 0.5_dp, 3, nd, db, 0, qb)
    call check(good .and. st.eq.0 .and. all(qb.eq.qs), 'batch equals single directions')
    call check_eq(peakmom_eval_pw_moments(vt, 3.0_dp, 0.0_dp, 1, 0, d, 0, q), 2, 'ndir 0')
    call check_eq(peakmom_eval_pw_moments(vt, 3.0_dp, 0.0_dp, 4, 1, d, 0, q), 2, 'p = 4')
    call check_eq(peakmom_eval_pw_moments(vt, 3.0_dp, 0.0_dp, 1, 1, d, -2, q), 2, &
         'order -2')
    call check_eq(peakmom_eval_pw_moments(vt, 3.0_dp, 0.0_dp, 1, 1, d, 64, q), 0, &
         'order 64')
    call check_eq(peakmom_eval_pw_moments(vt, 3.0_dp, 0.0_dp, 1, 1, d, 65, q), 2, &
         'order 65')
    call check_eq(peakmom_eval_pw_moments(vt, 1.0e9_dp, 0.0_dp, 1, 1, d, 0, q), 2, &
         'k diam above 1e8')
    call check_eq(peakmom_eval_pw_moments(vt, 3.0_dp, 0.0_dp, 1, 1, d, 0), 1, 'null pmom')
    call check_eq(peakmom_eval_pw_moments(vt, 3.0_dp, 0.0_dp, 1, 1, 2*d, 0, q), 2, &
         'not unit')
    call check_eq(peakmom_eval_pw_moments(vt, 3.0_dp, inf(), 1, 1, d, 0, q), 3, &
         'nonfinite k')
    call check_eq(peakmom_eval_pw_moments([vt(1:3), vt(1:3), vt(7:9)], 3.0_dp, 0.0_dp, &
         1, 1, d, 0, q), 4, 'degenerate')
    call check_eq(peakmom_eval_pw_moments(vt + 200*[d, d, d], 1.0_dp, -10.0_dp, 1, 1, d, &
         0, q), 3, 'overflow')

! Finished
    return
  end subroutine status_pw


!=========================================================================================
! Fast preset (order -1): each band of tab:fast gives the blocks of its forced order
! bitwise; all rows: fast_orders; thin bodies: fast_near_frozen; kd >= 4, point and
! plane-wave entries: those of order 0.

  subroutine fast_preset()
    implicit none

! Local variables
    real(c_double) :: l, dm, x(3, 1), d(3)
    complex(c_double_complex) :: s(3, 1), sp(3, 1), gs(3, 3, 1), s0(3, 1), sp0(3, 1)
    complex(c_double_complex) :: gs0(3, 3, 1), q(3), q0(3)
    integer :: st, st0

    call fast_same(partner('self'), (2.0_dp, 0.0_dp), 15, 6, 'self: order 6')
    call fast_same(partner('edge'), (2.0_dp, 0.0_dp), 1, 6, 'edge: order 6')
    call fast_same(fast_away(0.45_dp), (1.0_dp, 0.0_dp), 15, 12, 'r 0.31: degree 12')
    call fast_same(fast_away(0.6_dp), (1.0_dp, 0.0_dp), 15, 8, 'r 0.41: degree 8')
    call fast_same(fast_away(0.9_dp), (1.0_dp, 0.0_dp), 15, 6, 'r 0.62: degree 6')
    call fast_same(fast_away(3.0_dp), (1.0_dp, 0.0_dp), 15, 3, 'r 2: degree 3')
    call fast_same(fast_away(30.0_dp), (0.0_dp, 0.0_dp), 4, 3, 'k = 0: degree 3')
    ! kd = |k| dm, dm the larger diameter of the pair.
    dm = tri_diam(reshape(vt, [3, 3]))
    l = 30
    call fast_same(fast_away(l), cmplx(1.99_dp/dm, 0, dp), 15, 3, 'kd 1.99: degree 3')
    call fast_same(fast_away(l), cmplx(2.01_dp/dm, 0, dp), 15, 6, 'kd 2.01: degree 6')
    call fast_same(fast_away(l), cmplx(3.99_dp/dm, 0, dp), 15, 6, 'kd 3.99: degree 6')
    call fast_same(fast_away(l), cmplx(4.01_dp/dm, 0, dp), 15, 0, 'kd 4.01: frozen')
    call fast_same(vt, cmplx(2.9_dp, 2.9_dp, dp)/dm, 15, 0, 'kd 4.1, self, lossy: frozen')
    call fast_same(3*fast_away(l), cmplx(1.4_dp/dm, 0, dp), 15, 0, &
         'kd 4.2 of the source: frozen')
    call fast_orders()
    call fast_near_frozen()
    x(:, 1) = [0.5_dp, 0.5_dp, 1.0_dp]
    st = peakmom_eval_point_moments(vt, 2.0_dp, 0.0_dp, 1, 1, x, -1, s, sp, gs)
    st0 = peakmom_eval_point_moments(vt, 2.0_dp, 0.0_dp, 1, 1, x, 0, s0, sp0, gs0)
    call check(st.eq.0 .and. st0.eq.0 .and. all(s.eq.s0) .and. all(sp.eq.sp0) .and. &
         all(gs.eq.gs0), 'point: frozen')
    d = [0.6_dp, 0.0_dp, 0.8_dp]
    st = peakmom_eval_pw_moments(vt, 3.0_dp, 0.0_dp, 1, 1, d, -1, q)
    st0 = peakmom_eval_pw_moments(vt, 3.0_dp, 0.0_dp, 1, 1, d, 0, q0)
    call check(st.eq.0 .and. st0.eq.0 .and. all(q.eq.q0), 'plane wave: frozen')

! Finished
    return
  end subroutine fast_preset


!=========================================================================================
! Orders of the fast preset at p = 1 to 3 are those of tab:fast, on each side of its
! limits; from kd = 4 those of the frozen table.

  subroutine fast_orders()
    implicit none

! Local variables
    real(dp), parameter :: r(8) = [r_far_edge, 0.34_dp, 0.36_dp, 0.51_dp, 0.76_dp, &
         1.01_dp, 1.51_dp, 3.01_dp]
    integer, parameter :: low(8) = [12, 12, 8, 6, 5, 3, 3, 3], &
         high(8) = [12, 12, 8, 6, 6, 6, 6, 6]
    integer, parameter :: route(3) = [route_near, route_nedge, route_rem]
    type(pm_opts), parameter :: fast = pm_opts(0, .true.)
    real(dp) :: a(3, 3)
    integer :: p, i

    a = reshape(vt, [3, 3])
    do p = 1, 3
      call check(all([(far_degree(fast, 1.99_dp, r(i), p, .false.), i = 1, 8)].eq. &
           low + 2*(p - 1)), 'fast far degrees, kd < 2')
      call check(all([(far_degree(fast, 2.0_dp, r(i), p, .true.), i = 1, 8)].eq. &
           high + 2*(p - 1)), 'fast far degrees, kd >= 2, lossy')
      call check(all([(route_order(fast, route(i), 3.99_dp, p), i = 1, 3)].eq. &
           2*p + 4) .and. touch_order(fast, a, a, p, 3.99_dp).eq.2*p + 4, &
           'fast touching and near orders')
      call check(all([(route_order(fast, route(i), 4.0_dp, p).eq. &
           route_order(pm_opts(), route(i), 4.0_dp, p), i = 1, 3)]) .and. &
           touch_order(fast, a, a, p, 4.0_dp).eq. &
           touch_order(pm_opts(), a, a, p, 4.0_dp), 'kd 4: frozen orders')
    end do

! Finished
    return
  end subroutine fast_orders


!=========================================================================================
! Pairs of thin bodies, k = 2: L and K of the fast preset within 2e-4 of the frozen ones,
! each on its own scale.

  subroutine fast_near_frozen()
    implicit none

! Local variables
    real(c_double), parameter :: o(3) = 0, thin(9) = [o, 1.0_dp, 0.0_dp, 0.0_dp, &
         0.0_dp, 0.15_dp, 0.0_dp], wide(9) = [o, 1.0_dp, 0.0_dp, 0.0_dp, &
         0.0_dp, 1.0_dp, 0.0_dp]

    call fast_close(thin, [0.1_dp, 0.05_dp, 0.3_dp, 1.1_dp, 0.1_dp, 0.3_dp, 1.0_dp, &
         0.25_dp, 0.35_dp], 'opposite faces, gap 0.3')
    call fast_close(thin, [0.2_dp, 0.05_dp, 0.1_dp, 0.9_dp, 0.4_dp, 0.6_dp, 0.3_dp, &
         0.7_dp, 0.5_dp], 'near pair with far edges')
    call fast_close(thin, [o, 0.9_dp, 0.1_dp, 0.12_dp, 0.8_dp, 0.35_dp, 0.3_dp], &
         'sharp vertex')
    call fast_close(wide, [o, -0.08_dp, 0.02_dp, 0.06_dp, -0.02_dp, -0.07_dp, 0.08_dp], &
         'small source at a vertex')

! Finished
    return
  end subroutine fast_near_frozen


!=========================================================================================
! L, K of the pair t, w at order -1 within 2e-4 of order 0, and not equal.

  subroutine fast_close(t, w, what)
    implicit none

! Parameters
    real(c_double), intent(in) :: t(9), w(9)
    character(len=*), intent(in) :: what

! Local variables
    complex(c_double_complex), target :: z(3, 3, 4), z0(3, 3, 4)
    real(c_double), target :: r(3, 3, 2), r0(3, 3, 2)
    real(dp) :: e
    integer :: st, st0, i

    st = blocks(t, w, (2.0_dp, 0.0_dp), 1, 1, 5, -1, z, r)
    st0 = blocks(t, w, (2.0_dp, 0.0_dp), 1, 1, 5, 0, z0, r0)
    do i = 1, 3, 2
      e = maxval(abs(z(:, :, i) - z0(:, :, i)))/maxval(abs(z0(:, :, i)))
      call check(st.eq.0 .and. st0.eq.0 .and. e.gt.0 .and. e.lt.2.0e-4_dp, &
           'fast against frozen, '//what//merge(', L', ', K', i.eq.1))
    end do

! Finished
    return
  end subroutine fast_close


!=========================================================================================
! vt moved by D along a fixed unit vector.

  function fast_away(dist) result(w)
    implicit none

! Parameters
    real(c_double), value :: dist
    real(c_double) :: w(9)

! Local variables
    integer :: j

    w = vt + [(dist*[0.6_dp, 0.0_dp, 0.8_dp], j = 1, 3)]

! Finished
    return
  end function fast_away


!=========================================================================================
! Blocks of vt, w at order -1 equal those at order.

  subroutine fast_same(w, k, ops, order, what)
    implicit none

! Parameters
    real(c_double), intent(in) :: w(9)
    complex(dp), value :: k
    integer, value :: ops, order
    character(len=*), intent(in) :: what

! Local variables
    complex(c_double_complex), target :: z(3, 3, 4), z0(3, 3, 4)
    real(c_double), target :: r(3, 3, 2), r0(3, 3, 2)
    integer :: st, st0

    z = 0
    z0 = 0
    r = 0
    r0 = 0
    st = blocks(vt, w, k, 1, 1, ops, -1, z, r)
    st0 = blocks(vt, w, k, 1, 1, ops, order, z0, r0)
    call check(st.eq.0 .and. st0.eq.0 .and. all(z.eq.z0) .and. all(r.eq.r0), what)

! Finished
    return
  end subroutine fast_same


!=========================================================================================
! The C entry equals the kernel at the default order on the pair vt, w, all ops, k = 2 -
! 0.4i, and at order 7 against the kernel at order 7.

  subroutine same_as_kernel(w)
    implicit none

! Parameters
    real(c_double), intent(in) :: w(9)

! Local variables
    complex(c_double_complex), target :: z(3, 3, 4), z0(3, 3, 4)
    real(c_double), target :: r(3, 3, 2), r0(3, 3, 2)
    type(pm_family) :: ft, fs
    integer :: st, st0, order

    call family(vt, ft)
    call family(w, fs)
    do order = 0, 7, 7
      z = 1
      r = 1
      z0 = 2
      r0 = 2
      st = blocks(vt, w, (2.0_dp, -0.4_dp), 1, 1, 15, order, z, r)
      call pm_tested_pair(reshape(vt, [3, 3]), reshape(w, [3, 3]), (2.0_dp, -0.4_dp), &
           ft, fs, 15, pm_opts(order), z0(:, :, 1), &
           z0(:, :, 2), z0(:, :, 3), z0(:, :, 4), r0(:, :, 1), r0(:, :, 2), st0)
      call check(st.eq.0 .and. st0.eq.0 .and. all(z.eq.z0) .and. all(r.eq.r0), &
           'blocks equal')
    end do

! Finished
    return
  end subroutine same_as_kernel


!=========================================================================================
! The RWG family of triangle v with the cached geometry of the entry.

  subroutine family(v, fam)
    implicit none

! Parameters
    real(c_double), intent(in) :: v(9)
    type(pm_family), intent(out) :: fam

! Local variables
    real(dp) :: q(3, 3)

    q = reshape(v, [3, 3])
    call pm_family_rwg(q, .false., fam)
    fam%dm = tri_diam(q)
    fam%csum = sum(q, 2)
    fam%rad = tri_radius(q)

! Finished
    return
  end subroutine family


!=========================================================================================
! The point entry equals the kernel at the default order and at order 9.

  subroutine same_points()
    implicit none

! Local variables
    complex(c_double_complex) :: s(3, 2), sp(3, 2), gs(3, 3, 2)
    complex(c_double_complex) :: s0(3, 2), sp0(3, 2), gs0(3, 3, 2)
    real(c_double) :: x(3, 2)
    integer :: st, st0, order

    x(:, 1) = [0.5_dp, 0.3_dp, 0.4_dp]
    x(:, 2) = [3.0_dp, -1.0_dp, 2.0_dp]
    do order = 0, 9, 9
      st = peakmom_eval_point_moments(vt, 2.0_dp, -0.4_dp, 1, 2, x, order, s, sp, gs)
      call pm_mom_point(reshape(vt, [3, 3]), 1, (2.0_dp, -0.4_dp), x, &
           pm_opts(order), s0, sp0, gs0, st0)
      call check(st.eq.0 .and. st0.eq.0 .and. all(s.eq.s0) .and. all(sp.eq.sp0) .and. &
           all(gs.eq.gs0), 'equal')
    end do

! Finished
    return
  end subroutine same_points

!=========================================================================================
! NaN in k or in a table entry: status 3, no block written (needs a compiler that keeps
! NaN tests in pm_compose).

  subroutine nan_input()
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    implicit none

! Local variables
    complex(c_double_complex), target :: z(3, 3)
    real(c_double), target :: fk(3, 3, 3), df(3, 3), dn(3, 3)
    real(dp) :: k(2), nan
    integer :: i, j

    nan = ieee_value(1.0_dp, ieee_quiet_nan)
    z = 7
    fk = 0
    df = 0
    dn = 0
    k = [3.0_dp, 0.0_dp]
    call check_eq(run_tables(k, fk, df, dn, z), 0, 'finite input')
    z = 7
    do i = 1, 2
      k(i) = nan
      call check_eq(run_tables(k, fk, df, dn, z), 3, 'NaN k')
      k = [3.0_dp, 0.0_dp]
    end do
    do j = 1, 3
      do i = 1, 3
        fk(i, j, 2) = nan
        call check_eq(run_tables(k, fk, df, dn, z), 3, 'NaN f')
        fk = 0
        df(i, j) = nan
        call check_eq(run_tables(k, fk, df, dn, z), 3, 'NaN div f')
        df = 0
        dn(i, j) = nan
        call check_eq(run_tables(k, fk, df, dn, z), 3, 'NaN div(n x f)')
        dn = 0
      end do
    end do
    call check(all(abs(z - 7).le.0), 'no block written')

! Finished
    return
  end subroutine nan_input



!=========================================================================================
! Status of L of vt (caller tables fk, df, dn) and vs (RWG).

  integer function run_tables(k, fk, df, dn, z)
    implicit none

! Parameters
    real(dp), intent(in) :: k(2)
    real(c_double), target, intent(in) :: fk(3, 3, 3), df(3, 3), dn(3, 3)
    complex(c_double_complex), target, intent(inout) :: z(3, 3)

    run_tables = peakmom_eval_tested_pair(vt, vs, k(1), k(2), 0, 1, 1, 3, 3, c_loc(fk), &
         c_loc(df), c_loc(dn), c_null_ptr, c_null_ptr, c_null_ptr, 1, 0, c_loc(z), &
         c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr)

! Finished
    return
  end function run_tables

!=========================================================================================
! Unit normal of vt.

  function normal() result(n)
    implicit none

! Local variables
    real(dp) :: n(3), q(3, 3)

    q = reshape(vt, [3, 3])
    n = cross3(q(:, 2) - q(:, 1), q(:, 3) - q(:, 1))
    n = n/norm2(n)

! Finished
    return
  end function normal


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
