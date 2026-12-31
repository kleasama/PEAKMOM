! Convergence and limits: the moments of order p - 1 as contractions of those of order p
! for every pair class, the point potentials and the plane-wave moments; the static limit
! k -> 0 of A and C against its closed forms; M(-conj k) = conj M(k) at strong loss and
! gain; the default orders against order 32 for every pair class and for far pairs of
! orders 2 and 3; the forced order of a pair, a point and a plane wave; near pairs at high
! |k| against their parts; caller tables of order 2 and 3 with 20 and 13 functions.  Runs
! the checks named on the command line.

program test_convergence
! Constants
  use, intrinsic :: iso_c_binding, only: c_double_complex, c_ptr, c_loc
  use pm_kinds, only: dp, pi4
! Interfaces
  use pm_geom, only: cross3, tri_normal, tri_diam
  use pm_orders, only: pm_opts, touch_order
  use pm_pw, only: pm_pw_order
  use pm_quadrature, only: pm_tri_rule, pm_tri_max_points
  use pm_moments, only: pm_mom_point, pm_mom_pw
  use pm_api, only: peakmom_eval_tested_pair
  use pm_compose, only: pm_family, pm_family_rwg
  use test_common, only: check, check_lt, bound, cls, vt, partner, nodes, blocks, &
       moments, opts, tri, rel, area, run_checks

  implicit none

! Constant definitions
! The triangle whose shape nodes are their barycentric coordinates.
  real(dp), parameter :: eye(9) = [1, 0, 0, 0, 1, 0, 0, 0, 1]
! The first and last slices of the families A, B, C and D in an array of moments.
  integer, parameter :: fam(2, 4) = reshape([1, 1, 2, 4, 5, 5, 6, 8], [2, 4])

  call run_checks(one)

contains

!=========================================================================================
! The check called name.

  subroutine one(name)
    implicit none

! Parameters
    character(len=*), intent(in) :: name

! Local variables
    integer :: i

    select case (name)
    case ('orders')
      do i = 1, size(cls)
        call orders(trim(cls(i)))
      end do
      call orders_points()
    case ('default_vs_32')
      call default_vs_32((2.4_dp, 0.0_dp), '2.4')
      call default_vs_32((2.0_dp, 4.0_dp), '2 + 4i')
      call default_vs_32((2.0_dp, -4.0_dp), '2 - 4i')
    case ('far_orders')
      call far_orders()
    case ('far_lossy')
      call far_lossy()
    case ('vertex_sharp')
      call vertex_sharp()
    case ('edge_high')
      call edge_high()
    case ('touch_low')
      call touch_low()
      call touch_limits()
    case ('forced_order')
      call forced_degree()
      call forced_order()
    case ('near_split')
      call near_split()
    case ('near_rows')
      call near_rows()
    case ('near_plateau')
      call near_plateau()
    case ('static')
      call static_a()
      call static_c()
    case ('conjugate')
      call conjugate_pairs()
      call conjugate_points()
    case ('tables')
      call tables(2)
      call tables(3)
    case default
      call check(.false., 'unknown check '//name)
    end select

! Finished
    return
  end subroutine one


!=========================================================================================
! A, B, C and D of vt and its partner in the class c at orders 1 to 3, k = 2.4: those of
! order p - 1 contract from those of order p within 1e-9 of each family (the default
! rules do not depend on p).

  subroutine orders(c)
    implicit none

! Parameters
    character(len=*), intent(in) :: c

! Local variables
    complex(c_double_complex) :: m1(3, 3, 8), m2(6, 6, 8), m3(10, 10, 8)
    integer :: st(3)

    call moments_vt(partner(c), (2.4_dp, 0.0_dp), 1, 0, m1, st(1), 1.0_dp)
    call moments_vt(partner(c), (2.4_dp, 0.0_dp), 2, 0, m2, st(2), 2.0_dp)
    call moments_vt(partner(c), (2.4_dp, 0.0_dp), 3, 0, m3, st(3), 3.0_dp)
    call check_lt(max(change(contract(3, m3), m2), change(contract(2, m2), m1)), &
         1.0e-9_dp, c//' pair, k = 2.4: A, B, C, D of orders 1, 2 contracted from 2, 3', &
         sum(st))

! Finished
    return
  end subroutine orders


!=========================================================================================
! The potentials S, S' and grad S at five points about vt and the plane-wave moments in
! three directions, k = 2.4: those of order p - 1 contract from those of order p within
! 1e-9.

  subroutine orders_points()
    implicit none

! Local variables
    complex(dp) :: y1(3, 5, 6), y2(6, 5, 6), y3(10, 5, 6)
    real(dp) :: e
    integer :: st(3), f

    call potentials(1, (2.4_dp, 0.0_dp), y1, st(1), 1.0_dp)
    call potentials(2, (2.4_dp, 0.0_dp), y2, st(2), 2.0_dp)
    call potentials(3, (2.4_dp, 0.0_dp), y3, st(3), 3.0_dp)
    e = 0
    do f = 1, 6
      e = max(e, maxval(abs(matmul(shrink(3), y3(:, :, f)) - y2(:, :, f))) / &
           maxval(abs(y2(:, :, f))), maxval(abs(matmul(shrink(2), y2(:, :, f)) - &
           y1(:, :, f)))/maxval(abs(y1(:, :, f))))
    end do
    call check_lt(e, 1.0e-9_dp, 'S, S'', grad S and the plane-wave moments of orders '// &
         '1 and 2 contracted from orders 2 and 3', sum(st))

! Finished
    return
  end subroutine orders_points


!=========================================================================================
! Every pair class at order 1 and k: A, B, C and D of the default orders within 1e-6 of
! order 32, each family in its 1-norm (the target of the default table).

  subroutine default_vs_32(k, what)
    implicit none

! Parameters
    complex(dp), value :: k
    character(len=*), intent(in) :: what

! Local variables
    complex(c_double_complex) :: r(3, 3, 8), x(3, 3, 8)
    real(dp) :: e
    integer :: i, st, st2

    do i = 1, size(cls)
      call moments_vt(partner(trim(cls(i))), k, 1, 32, r, st, -1.0_dp)
      call moments_vt(partner(trim(cls(i))), k, 1, 0, x, st2, -2.0_dp)
      e = change(x, r)
      call check_lt(e, bound, trim(cls(i))//' pair, k = '//what//': default orders '// &
           'within 1e-6 of order 32', st + st2)
    end do

! Finished
    return
  end subroutine default_vs_32


!=========================================================================================
! A pair of diameter 1 at a distance of a quarter of it, orders 2 and 3, k = 1: A, B, C
! and D of the default degrees within 1e-7 of order 32 (moments cancel in the blocks: a
! tenth of the target).

  subroutine far_orders()
    implicit none

! Local variables
    real(dp), parameter :: t(9) = [0.0_dp, 0.0_dp, 0.0_dp, -0.44_dp, 0.1_dp, 0.24_dp, &
         0.49_dp, -0.14_dp, -0.05_dp]
    real(dp), parameter :: v(9) = [0.06_dp, 0.28_dp, -0.35_dp, 0.29_dp, 0.12_dp, &
         0.61_dp, 0.27_dp, 0.17_dp, 0.11_dp]
    complex(c_double_complex) :: r(10, 10, 8), x(10, 10, 8)
    real(dp) :: e
    integer :: p, m, f, st, st2

    do p = 2, 3
      m = (p + 1)*(p + 2)/2
      call moments(t, v, p, (1.0_dp, 0.0_dp), 15, 32, r, st)
      call moments(t, v, p, (1.0_dp, 0.0_dp), 15, 0, x, st2)
      e = 0
      do f = 1, 4
        e = max(e, maxval(abs(x(1:m, 1:m, fam(1, f):fam(2, f)) - &
             r(1:m, 1:m, fam(1, f):fam(2, f))))/ &
             maxval(abs(r(1:m, 1:m, fam(1, f):fam(2, f)))))
      end do
      call check_lt(e, 0.1_dp*bound, 'far pair at order '//achar(48 + p)// &
           ': default degrees within 1e-7 of order 32', st + st2)
    end do

! Finished
    return
  end subroutine far_orders


!=========================================================================================
! Far pairs in lossy media from a search for the largest error of the frozen degrees, one
! per distance row 0.25, 0.35, 1.

  subroutine far_lossy()
    implicit none

! Local variables
    real(dp), parameter :: v(9, 2, 3) = reshape([ &
         0.0_dp, 0.0_dp, 0.0_dp, 1.2197_dp, -0.4003_dp, 0.5441_dp, 0.0931_dp, &
         -0.7105_dp, 0.6389_dp, 0.5684_dp, -0.4588_dp, 0.0231_dp, 0.5773_dp, &
         -0.4501_dp, 0.0192_dp, 0.5878_dp, -0.4621_dp, 0.0234_dp, 0.0_dp, 0.0_dp, &
         0.0_dp, 0.4171_dp, 0.2444_dp, -0.1374_dp, -0.3811_dp, 1.0347_dp, -0.1084_dp, &
         0.0142_dp, 0.465_dp, -0.5008_dp, 0.0057_dp, 0.4815_dp, -0.5006_dp, &
         -0.0281_dp, 0.4913_dp, -0.4991_dp, 0.0_dp, 0.0_dp, 0.0_dp, -0.0723_dp, &
         0.1448_dp, 0.0916_dp, 0.8084_dp, 0.469_dp, 0.1214_dp, 1.761_dp, 0.6509_dp, &
         0.1306_dp, 1.7431_dp, 0.6582_dp, 0.1205_dp, 1.7268_dp, 0.6809_dp, &
         0.1313_dp], [9, 2, 3])

    call searched('lossy far pair', v, [(0.0_dp, 5.73_dp), (10.06_dp, 10.06_dp), &
         (0.0_dp, 4.23_dp)])

! Finished
    return
  end subroutine far_lossy


!=========================================================================================
! Common-vertex pairs from the same search, one per sharp limit of touch_order: thin
! (height / diameter 0.05), 10 deg from side to side, 13 deg from side to face.

  subroutine vertex_sharp()
    implicit none

! Local variables
    real(dp), parameter :: v(9, 2, 3) = reshape([ &
         -0.0438_dp, 0.4011_dp, -0.3736_dp, -0.0413_dp, 0.2657_dp, &
         -0.2125_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.5646_dp, 0.4655_dp, &
         -0.7754_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.017_dp, -0.0388_dp, &
         -0.0929_dp, -0.1419_dp, 0.2919_dp, -0.0037_dp, 0.0239_dp, &
         0.0332_dp, -0.0939_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.5302_dp, &
         -0.2953_dp, 0.9082_dp, -0.4115_dp, 0.6994_dp, 0.1182_dp, 0.0_dp, &
         0.0_dp, 0.0_dp, -0.2231_dp, 0.3946_dp, -1.1304_dp, 0.0_dp, 0.0_dp, &
         0.0_dp, 0.4381_dp, -0.0253_dp, -0.1705_dp, 0.5229_dp, 0.0489_dp, &
         0.7377_dp, 0.4251_dp, -0.2446_dp, -0.6368_dp, 0.0_dp, 0.0_dp, &
         0.0_dp], [9, 2, 3])

    call searched('sharp vertex pair', v, [(0.937_dp, 0.0_dp), (0.0_dp, 1.264_dp), &
         (0.0_dp, 1.419_dp)])

! Finished
    return
  end subroutine vertex_sharp


!=========================================================================================
! Thin pair with a common edge at p = 3, |k| diam = 24, from the same search: moments at
! the default order against order 32 within 1e-8 (RT(3) blocks: 200 times the error).

  subroutine edge_high()
    implicit none

! Local variables
    real(dp), parameter :: t(9) = [-0.2981_dp, 1.2241_dp, -1.9515_dp, 0.3667_dp, &
         -0.3027_dp, -0.0469_dp, 0.2719_dp, -0.5101_dp, -0.0444_dp]
    real(dp), parameter :: v(9) = [0.2719_dp, -0.5101_dp, -0.0444_dp, 0.1618_dp, &
         -0.8812_dp, -0.1058_dp, 0.3667_dp, -0.3027_dp, -0.0469_dp]
    complex(c_double_complex) :: x(10, 10, 8), y(10, 10, 8)
    real(dp) :: e(4)
    integer :: l, st, st2

    call moments(t, v, 3, (9.02_dp, 0.0_dp), 15, 0, x, st)
    call moments(t, v, 3, (9.02_dp, 0.0_dp), 15, 32, y, st2)
    do l = 1, 4
      e(l) = maxval(abs(x(:, :, fam(1, l):fam(2, l)) - y(:, :, fam(1, l):fam(2, l))))/ &
           maxval(abs(y(:, :, fam(1, l):fam(2, l))))
    end do
    call check_lt(e, 1.0e-8_dp, 'edge pair, p = 3, |k| diam = 24, thin: default order', &
         st + st2)

! Finished
    return
  end subroutine edge_high


!=========================================================================================
! Worst common edge and common vertex pairs of the search in the first kd band, where
! well-shaped pairs take lower orders.

  subroutine touch_low()
    implicit none

! Local variables
    real(dp), parameter :: v(9, 2, 2) = reshape([ &
         0.0_dp, 0.0_dp, 0.0_dp, 0.2335_dp, 0.4585_dp, 0.4368_dp, 0.3479_dp, 0.4937_dp, &
         -0.5792_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.2335_dp, 0.4585_dp, 0.4368_dp, &
         0.4923_dp, 0.6771_dp, -0.7081_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.2663_dp, &
         0.2863_dp, -0.1046_dp, 0.5463_dp, -0.085_dp, 0.3969_dp, 0.5463_dp, -0.085_dp, &
         0.3969_dp, 0.7847_dp, 0.0109_dp, 0.0026_dp, 0.3763_dp, -0.5193_dp, &
         0.1582_dp], [9, 2, 2])

    call searched('well-shaped touching pair, |k| diam <= 1', v, &
         [(0.618_dp, 0.532_dp), (0.432_dp, 1.389_dp)])

! Finished
    return
  end subroutine touch_low


!=========================================================================================
! Orders of touch_order at p = 1, 2, 3 on each side of its limits.  T: right isosceles
! triangle (height / diameter 0.5) on the x and y axes; partners in its plane.

  subroutine touch_limits()
    implicit none

! Local variables
    real(dp), parameter :: t(3, 3) = reshape([0, 0, 0, 1, 0, 0, 0, 1, 0], [3, 3])
    real(dp), parameter :: e(3, 3) = reshape([0, 0, 0, 1, 0, 0, 0, -1, 0], [3, 3])
    real(dp), parameter :: slim(3) = [0.5_dp, -0.45_dp, 0.0_dp]

    call expect('edge, |k| diam 1', t, e, 1.0_dp, [12, 14, 14])
    call expect('edge, |k| diam 1.01', t, e, 1.01_dp, [16, 16, 16])
    call expect('edge, height 0.45', t, reshape([e(:, 1:2), slim], [3, 3]), 1.0_dp, &
         [16, 16, 16])
    call expect('vertex 45 deg, |k| diam 1', t, turned(45), 1.0_dp, [8, 12, 14])
    call expect('vertex 45 deg, |k| diam 1.01', t, turned(45), 1.01_dp, [10, 12, 14])
    call expect('vertex 40 deg', t, turned(40), 1.0_dp, [10, 12, 14])
    call expect('vertex 25 deg', t, turned(25), 1.0_dp, [14, 16, 18])

! Finished
    return
  end subroutine touch_limits


!=========================================================================================
! T of touch_limits turned about its right angle: gap deg from its first side to the y
! axis.

  pure function turned(gap) result(s)
    implicit none

! Parameters
    integer, value :: gap
    real(dp) :: s(3, 3)

! Local variables
    real(dp) :: a

    a = (90 + gap)*pi4/720
    s = reshape([0.0_dp, 0.0_dp, 0.0_dp, cos(a), sin(a), 0.0_dp, -sin(a), cos(a), &
         0.0_dp], [3, 3])

! Finished
    return
  end function turned


!=========================================================================================
! Checks the default touch_order of t, s at |k| diam kd for p = 1, 2, 3.

  subroutine expect(what, t, s, kd, n)
    implicit none

! Parameters
    character(len=*), intent(in) :: what
    real(dp), intent(in) :: t(3, 3), s(3, 3), kd
    integer, intent(in) :: n(3)

! Local variables
    integer :: p

    call check(all([(touch_order(pm_opts(), t, s, p, kd), p = 1, 3)].eq.n), &
         'touching order: '//what)

! Finished
    return
  end subroutine expect


!=========================================================================================
! RWG blocks of the pairs v (9, 2, :) at k in the norm of the accuracy gate: default order
! against order 32 within 1e-6.

  subroutine searched(what, v, k)
    implicit none

! Parameters
    character(len=*), intent(in) :: what
    real(dp), intent(in) :: v(:, :, :)
    complex(dp), intent(in) :: k(:)

! Local variables
    complex(dp) :: z(3, 3, 4), z32(3, 3, 4)
    real(dp) :: r(3, 3, 2)
    integer :: i, st

    do i = 1, size(k)
      st = blocks(v(:, 1, i), v(:, 2, i), k(i), 1, 1, 15, 32, z32, r)
      st = st + blocks(v(:, 1, i), v(:, 2, i), k(i), 1, 1, 15, 0, z, r)
      call check_lt(maxval(abs(z - z32))/maxval(abs(z32)), bound, what//' '// &
           achar(48 + i)//': default against order 32', st)
    end do

! Finished
    return
  end subroutine searched


!=========================================================================================
! A forced order n of a far pair is the degree of the rule: A equals the double sum with
! the rule of degree n, n = 1 to 12.  At n = 2 the edge integrals keep degree 2.

  subroutine forced_degree()
    implicit none

! Local variables
    complex(dp), parameter :: k = (1.0_dp, 0.0_dp)
    real(dp) :: b(3, pm_tri_max_points), w(pm_tri_max_points), v(9), r, e, x(3), y(3)
    complex(c_double_complex) :: m(10, 10, 8), m2(10, 10, 8)
    complex(dp) :: a(3, 3)
    integer :: n, nd, nq, i, j, l, st, sr

    v = vt + [([6.0_dp, 0.8_dp, 1.4_dp], i = 1, 3)]
    e = 0
    sr = 0
    do n = 1, 12
      call pm_tri_rule(n, nd, nq, b, w, st)
      sr = sr + st
      call moments(vt, v, 1, k, 1, n, m, st)
      sr = sr + st
      a = 0
      do i = 1, nq
        x = matmul(tri(vt), b(:, i))
        do j = 1, nq
          y = matmul(tri(v), b(:, j))
          r = norm2(x - y)
          do l = 1, 3
            a(:, l) = a(:, l) + w(i)*w(j)*area(vt)*area(v)*b(:, i)*b(l, j)* &
                 exp((0.0_dp, 1.0_dp)*k*r)/(pi4*r)
          end do
        end do
      end do
      e = max(e, maxval(abs(a - m(1:3, 1:3, 1)))/maxval(abs(a)))
    end do
    call check_lt(e, 1.0e-12_dp, 'far pair, forced order n: rule of degree n', sr)
    call moments(vt, v, 1, k, 15, 2, m, st)
    call moments(vt, v, 1, k, 15, 32, m2, sr)
    e = 0
    do l = 1, 4
      e = max(e, maxval(abs(m(1:3, 1:3, fam(1, l):fam(2, l)) - &
           m2(1:3, 1:3, fam(1, l):fam(2, l))))/ &
           maxval(abs(m2(1:3, 1:3, fam(1, l):fam(2, l)))))
    end do
    call check_lt(e, 0.02_dp, 'far pair, order 2 against 32: A, B, C and D within 2 '// &
         'per cent', st + sr)

! Finished
    return
  end subroutine forced_degree


!=========================================================================================
! The default order of a near pair (gap above 0.01 diam, 8 < kd < 16) is 12, of a point
! 10, of a self pair 8 (p = 3: 10), of a plane wave pm_pw_order - 2: the same as that
! forced order, not the next one.

  subroutine forced_order()
    implicit none

! Local variables
    complex(dp), parameter :: k = (10.0_dp, 0.0_dp)
    real(dp), parameter :: x(3, 1) = reshape([0.5_dp, 0.3_dp, 0.42_dp], [3, 1])
    complex(c_double_complex) :: m(10, 10, 8), mn(10, 10, 8)
    complex(dp) :: s(10, 1, 3), sp(10, 1), gs(3, 10, 1)
    real(dp) :: e(4, 2), ep(2), es(2), ew(2)
    complex(dp) :: pw(10, 1, 3)
    integer :: l, i, p, n, st, sr

    call moments(vt, partner('near'), 1, k, 15, 0, m, sr)
    call pm_mom_point(tri(vt), 1, k, x, opts(0), s(:, :, 3), sp, gs, st)
    sr = sr + st
    do i = 1, 2
      call moments(vt, partner('near'), 1, k, 15, 11 + i, mn, st)
      sr = sr + st
      do l = 1, 4
        e(l, i) = maxval(abs(mn(1:3, 1:3, fam(1, l):fam(2, l)) - &
             m(1:3, 1:3, fam(1, l):fam(2, l))))/ &
             maxval(abs(m(1:3, 1:3, fam(1, l):fam(2, l))))
      end do
      call pm_mom_point(tri(vt), 1, k, x, opts(9 + i), s(:, :, i), sp, gs, st)
      sr = sr + st
      ep(i) = maxval(abs(s(1:3, 1, i) - s(1:3, 1, 3)))/maxval(abs(s(1:3, 1, 3)))
    end do
    call check_lt(maxval(e(:, 1)), 1.0e-14_dp, 'near pair: default order 12', sr, &
         minval(e(:, 2)).gt.1.0e-14_dp)
    call check_lt(ep(1), 1.0e-14_dp, 'point: default order 10', also=ep(2).gt.1.0e-14_dp)
    do p = 1, 3
      n = merge(8, 10, p.le.2)
      call moments(vt, vt, p, 0.1_dp*k, 1, 0, m, sr)
      do i = 1, 2
        call moments(vt, vt, p, 0.1_dp*k, 1, n + i - 1, mn, st)
        l = (p + 1)*(p + 2)/2
        es(i) = maxval(abs(mn(1:l, 1:l, 1) - m(1:l, 1:l, 1)))/maxval(abs(m(1:l, 1:l, 1)))
      end do
      call check_lt(es(1), 1.0e-15_dp, 'self pair: default order', sr + st, &
           es(2).gt.1.0e-14_dp)
    end do
    n = pm_pw_order(0.1_dp*abs(k)*tri_diam(tri(vt))) - 2
    call pm_mom_pw(tri(vt), 3, 0.1_dp*k, reshape([0.6_dp, 0.0_dp, 0.8_dp], [3, 1]), &
         opts(0), pw(:, :, 3), sr)
    do i = 1, 2
      call pm_mom_pw(tri(vt), 3, 0.1_dp*k, reshape([0.6_dp, 0.0_dp, 0.8_dp], [3, 1]), &
           opts(n + 1 - i), pw(:, :, i), st)
      ew(i) = maxval(abs(pw(:, 1, i) - pw(:, 1, 3)))/maxval(abs(pw(:, 1, 3)))
    end do
    call check_lt(ew(1), 1.0e-15_dp, 'plane wave: default order', sr + st, &
         ew(2).gt.1.0e-14_dp)

! Finished
    return
  end subroutine forced_order


!=========================================================================================
! Moments of a near pair of diameter 1 at k = 24, within 1e-7 of the sum over the 4
! congruent sub-triangles of T': |k| diam half as large, another remainder rule.

  subroutine near_split()
    implicit none

! Local variables
    complex(dp), parameter :: k = (24.0_dp, 0.0_dp)
    real(dp), parameter :: t(9) = [0.0_dp, 0.0_dp, 0.0_dp, 0.085_dp, 0.607_dp, &
         -0.167_dp, 0.758_dp, 0.394_dp, -0.519_dp]
    real(dp), parameter :: v(9) = [0.755_dp, 0.402_dp, -0.519_dp, 1.223_dp, 0.785_dp, &
         -0.866_dp, 1.61_dp, 0.477_dp, -1.032_dp]

    call sub_sum(t, v, k, 0.1_dp*bound, 'near pair, k = 24: sum over 4 sub-triangles')

! Finished
    return
  end subroutine near_split


!=========================================================================================
! A, B and C of t, v (default orders, p = 1) within tol of the sum over the 4
! congruent sub-triangles of T' = v.

  subroutine sub_sum(t, v, k, tol, what)
    implicit none

! Parameters
    real(dp), intent(in) :: t(9), v(9)
    complex(dp), value :: k
    real(dp), value :: tol
    character(len=*), intent(in) :: what

! Local variables
! Barycentric coordinates of the vertices of the sub-triangles.
    real(dp), parameter :: b(3, 3, 4) = 0.5_dp*reshape([2, 0, 0, 1, 1, 0, 1, 0, 1, 1, 1, &
         0, 0, 2, 0, 0, 1, 1, 1, 0, 1, 0, 1, 1, 0, 0, 2, 0, 1, 1, 1, 0, 1, 1, 1, 0], &
         [3, 3, 4])
    complex(c_double_complex) :: x(10, 10, 8), y(10, 10, 8)
    complex(dp) :: a(3, 3, 5)
    real(dp) :: e(3)
    integer :: i, l, st, st2

    call moments(t, v, 1, k, 7, 0, x, st)
    a = 0
    do i = 1, 4
      call moments(t, [matmul(tri(v), b(:, :, i))], 1, k, 7, 0, y, st2)
      st = st + st2
      do l = 1, 5
        a(:, :, l) = a(:, :, l) + matmul(y(1:3, 1:3, l), transpose(b(:, :, i)))
      end do
    end do
    do l = 1, 3
      e(l) = maxval(abs(a(:, :, fam(1, l):fam(2, l)) - &
           x(1:3, 1:3, fam(1, l):fam(2, l))))/ &
           maxval(abs(a(:, :, fam(1, l):fam(2, l))))
    end do
    call check_lt(e, tol, what, st)

! Finished
    return
  end subroutine sub_sum


!=========================================================================================
! Near rows at their worst pairs.  p = 2, slim T beside a small T', |k| diam 1: outer
! order (all moments against order 32).  p = 1, small T beside a slim T', k = 9.423i,
! |k| diam 8, and a vertex pair, |k| diam 16: remainder degree (moments against the sum
! over the 4 congruent sub-triangles of T').

  subroutine near_rows()
    implicit none

! Local variables
    real(dp), parameter :: t2(9) = [0.0_dp, 0.0_dp, 0.0_dp, 0.772_dp, 0.221_dp, &
         0.599_dp, -0.045_dp, -0.038_dp, -0.113_dp]
    real(dp), parameter :: v2(9) = [0.322_dp, -0.004_dp, 0.338_dp, 0.323_dp, 0.001_dp, &
         0.294_dp, 0.247_dp, -0.021_dp, 0.231_dp]
    real(dp), parameter :: t1(9) = [0.0_dp, 0.0_dp, 0.0_dp, -0.023_dp, 0.055_dp, &
         0.027_dp, -0.046_dp, 0.059_dp, 0.055_dp]
    real(dp), parameter :: v1(9) = [-0.373_dp, 0.006_dp, -0.213_dp, -0.484_dp, &
         -0.089_dp, 0.623_dp, 0.296_dp, 0.028_dp, 0.309_dp]
    real(dp), parameter :: t3(9) = [0.0_dp, 0.0_dp, 0.0_dp, &
         -0.0682_dp, 0.1357_dp, 0.0176_dp, &
         -0.0616_dp, 0.14_dp, 0.0189_dp]
    real(dp), parameter :: v3(9) = [-0.1299_dp, -0.1634_dp, 0.4497_dp, &
         -0.0682_dp, 0.1357_dp, 0.0176_dp, &
         0.0767_dp, 0.1962_dp, -0.4603_dp]
    complex(c_double_complex) :: x(10, 10, 8), y(10, 10, 8)
    real(dp) :: e
    integer :: l, st, st2

    call moments(t2, v2, 2, (0.897_dp, 0.0_dp), 15, 0, x, st)
    call moments(t2, v2, 2, (0.897_dp, 0.0_dp), 15, 32, y, st2)
    e = 0
    do l = 1, 4
      e = max(e, maxval(abs(x(1:6, 1:6, fam(1, l):fam(2, l)) - &
           y(1:6, 1:6, fam(1, l):fam(2, l))))/ &
           maxval(abs(y(1:6, 1:6, fam(1, l):fam(2, l)))))
    end do
    call check_lt(e, 1.0e-7_dp, 'near pair, p = 2, slim T: default order', st + st2)
    call sub_sum(t1, v1, (0.0_dp, 9.423_dp), 1.0e-7_dp, &
         'near pair, k = 9.423i, slim T'': sum over 4 sub-triangles')
    call sub_sum(t3, v3, (11.31_dp, 11.31_dp), 6.0e-8_dp, &
         'vertex pair, |k| diam 16, slim T'': sum over 4 sub-triangles')

! Finished
    return
  end subroutine near_rows


!=========================================================================================
! The small triangle facing an edge of the equilateral triangle at gap/d 0.24 + j ulp,
! j = -6, -2, 2, 6, k d 0.3, order 2: A within 1e-6 of the
! reference of reference.py at gap/d 0.24, converged to 1e-14.

  subroutine near_plateau()
    implicit none

! Local variables
    real(dp), parameter :: t(9) = [0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, &
         0.5_dp, 0.8660254037844386_dp, 0.0_dp]
    real(dp), parameter :: h = 0.017320508075688773_dp, r(72) = [ &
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
    complex(dp), parameter :: a0(6, 6) = reshape(cmplx(r(1:71:2), r(2:72:2), dp), [6, 6])
    complex(dp) :: a(10, 10, 8)
    real(dp) :: g, e(4)
    integer :: j, st(4)

    do j = 1, 4
      g = 0.24_dp + (4*j - 10)*2.0_dp**(-55)
      call moments(t, [0.49_dp, -(g + h), 0.0_dp, 0.51_dp, -(g + h), 0.0_dp, 0.5_dp, -g, &
           0.0_dp], 2, (0.3_dp, 0.0_dp), 1, 0, a, st(j))
      e(j) = rel([a(1:6, 1:6, 1)], [a0])
    end do
    call check_lt(e, bound, 'small triangle facing an edge at gap/d 0.24 + j ulp: A '// &
         'within 1e-6 of the reference', sum(st))

! Finished
    return
  end subroutine near_plateau


!=========================================================================================
! The static limit of A at order 1 and k = 0.01 for every pair class: with w = int N_i
! int N_j/(4 pi), Im A/k = int int sin(kR)/(kR) N_i N_j/(4 pi R) R lies within
! [1 - (kd)^2/6, 1] w and Re A - A(0) within [-k^2 d/2, 0] w, d the largest distance of
! the two triangles, both to 1e-9 of A (order 32).

  subroutine static_a()
    implicit none

! Local variables
    real(dp), parameter :: k = 0.01_dp
    complex(dp) :: a(10, 10, 8), a0(10, 10, 8), x(3, 3), y(3, 3)
    real(dp) :: v(9), w(3, 3), d, s
    integer :: i, st, st0

    do i = 1, size(cls)
      v = partner(trim(cls(i)))
      a = 1
      a0 = 2
      call moments(vt, v, 1, cmplx(k, 0.0_dp, dp), 1, 32, a, st)
      call moments(vt, v, 1, (0.0_dp, 0.0_dp), 1, 32, a0, st0)
      w = area(vt)*area(v)/(9*pi4)
      d = reach(v)
      s = 1.0e-9_dp*maxval(abs(a(1:3, 1:3, 1)))
      x = a(1:3, 1:3, 1)
      y = a(1:3, 1:3, 1) - a0(1:3, 1:3, 1)
      call check_lt([x%im - k*w, (1 - (k*d)**2/6)*k*w - x%im, y%re, -k**2*d/2*w - y%re], &
           s, trim(cls(i))//' pair, k = 0.01: Im A/k and Re A - A(0) within their '// &
           'static-limit bounds', st + st0)
    end do

! Finished
    return
  end subroutine static_a


!=========================================================================================
! The static limit of C at order 1 and k = 0.1 for the pair classes off the plane of vt:
! Im C/k^3 = int int N_i N_j h/(12 pi) (1 + O((kR)^2)), h = n'.(x - p'_1), in closed form
! int N_j area (sum h_l + h_i)/(144 pi), within (kd)^2/10 of the same with |h| and 1e-9
! of C (order 32).

  subroutine static_c()
    implicit none

! Local variables
    real(dp), parameter :: k = 0.1_dp
    integer, parameter :: off(4) = [2, 3, 4, 5]
    complex(dp) :: c(10, 10, 8)
    real(dp) :: v(9), h(3), c0(3, 3), b(3, 3), d
    integer :: i, j, st

    do i = 1, size(off)
      v = partner(trim(cls(off(i))))
      c = 1
      call moments(vt, v, 1, cmplx(k, 0.0_dp, dp), 4, 32, c, st)
      h = matmul(tri_normal(tri(v)), tri(vt) - spread(v(1:3), 2, 3))
      do j = 1, 3
        c0(j, :) = area(v)/3*area(vt)*(sum(h) + h(j))/(36*pi4)
        b(j, :) = area(v)/3*area(vt)*(sum(abs(h)) + abs(h(j)))/(36*pi4)
      end do
      d = reach(v)
      b = (k*d)**2/10*b + 1.0e-9_dp*maxval(abs(c(1:3, 1:3, 5)))/k**3
      call check_lt([abs(c(1:3, 1:3, 5)%im/k**3 - c0)/b], 1.0_dp, trim(cls(off(i)))// &
           ' pair, k = 0.1: Im C/k^3 within its static-limit bound', st)
    end do

! Finished
    return
  end subroutine static_c


!=========================================================================================
! Every pair class at order 2 and the RWG blocks at k = 2 + 20i and 2 - 20i: the moments
! and blocks at -conj k are the conjugates of those at k, to 1e-13.

  subroutine conjugate_pairs()
    implicit none

! Local variables
    complex(dp), parameter :: ks(2) = [(2.0_dp, 20.0_dp), (2.0_dp, -20.0_dp)]
    complex(c_double_complex) :: x(6, 6, 8), y(6, 6, 8), z(3, 3, 4), u(3, 3, 4)
    real(dp) :: e, r(3, 3, 2)
    integer :: i, j, l, st, st2
    logical :: ok

    do j = 1, size(ks)
      ok = .true.
      e = 0
      do i = 1, size(cls)
        call moments_vt(partner(trim(cls(i))), ks(j), 2, 0, x, st, 1.0_dp)
        call moments_vt(partner(trim(cls(i))), -conjg(ks(j)), 2, 0, y, st2, 2.0_dp)
        ok = ok .and. st.eq.0 .and. st2.eq.0
        e = max(e, change(x, conjg(y)))
        z = 1
        u = 2
        st = blocks(vt, partner(trim(cls(i))), ks(j), 1, 1, 15, 0, z, r)
        st2 = blocks(vt, partner(trim(cls(i))), -conjg(ks(j)), 1, 1, 15, 0, u, r)
        ok = ok .and. st.eq.0 .and. st2.eq.0
        do l = 1, 4
          e = max(e, maxval(abs(z(:, :, l) - conjg(u(:, :, l))))/ &
               max(maxval(abs(z(:, :, l))), maxval(abs(z(:, :, 1)))))
        end do
      end do
      call check_lt(e, 1.0e-13_dp, 'every pair class, k = 2 '// &
           merge('+', '-', ks(j)%im.gt.0)//' 20i: A, B, C, D and the RWG blocks at '// &
           '-conj k conjugate', also=ok)
    end do

! Finished
    return
  end subroutine conjugate_pairs


!=========================================================================================
! The potentials and plane-wave moments of orders_points at k = 2 + 20i and 2 - 20i: those
! at -conj k are the conjugates of those at k, to 1e-13.

  subroutine conjugate_points()
    implicit none

! Local variables
    complex(dp), parameter :: ks(2) = [(2.0_dp, 20.0_dp), (2.0_dp, -20.0_dp)]
    complex(dp) :: y(6, 5, 6), u(6, 5, 6)
    integer :: j, f, st, st2
    real(dp) :: e, s

    do j = 1, size(ks)
      call potentials(2, ks(j), y, st, 1.0_dp)
      call potentials(2, -conjg(ks(j)), u, st2, 2.0_dp)
      e = 0
      s = huge(s)
      do f = 1, 6
        s = min(s, maxval(abs(y(:, :, f))))
        e = max(e, maxval(abs(y(:, :, f) - conjg(u(:, :, f))))/maxval(abs(y(:, :, f))))
      end do
      call check_lt(e, 1.0e-13_dp, 'k = 2 '//merge('+', '-', ks(j)%im.gt.0)// &
           ' 20i: S, S'', grad S and the plane-wave moments at -conj k conjugate', st + &
           st2, s.gt.0)
    end do

! Finished
    return
  end subroutine conjugate_points


!=========================================================================================
! The blocks of 20 test and 13 source functions of degree up to p, carried as caller
! tables of order p, for the self, common-edge, common-vertex, near and far pairs at
! k = 2.4: L and K reciprocal under the swap of the triangles and their tables, and the
! RWG functions placed in three columns of each table give the built-in RWG blocks there,
! within 1e-6.

  subroutine tables(p)
    implicit none

! Parameters
    integer, value :: p

! Local variables
    integer, parameter :: ct(3) = [4, 11, 17], cs(3) = [2, 8, 13]
    real(dp), target :: ft(3, (p + 1)*(p + 2)/2, 20), dt((p + 1)*(p + 2)/2, 20)
    real(dp), target :: nt((p + 1)*(p + 2)/2, 20), fs(3, (p + 1)*(p + 2)/2, 13)
    real(dp), target :: ds((p + 1)*(p + 2)/2, 13), ns((p + 1)*(p + 2)/2, 13)
    complex(c_double_complex), target :: z(20, 13, 4), zr(13, 20, 4), zb(3, 3, 4)
    real(dp) :: v(9), e, r(3, 3, 2)
    integer :: i, l, st(3)

    call fields(vt, p, ct, ft, dt, nt)
    do i = 1, size(cls)
      v = partner(trim(cls(i)))
      call fields(v, p, cs, fs, ds, ns)
      z = 1
      zr = 2
      zb = 3
      st(1) = tblocks(vt, v, p, [c_loc(ft), c_loc(dt), c_loc(nt), c_loc(fs), c_loc(ds), &
           c_loc(ns)], z)
      st(2) = tblocks(v, vt, p, [c_loc(fs), c_loc(ds), c_loc(ns), c_loc(ft), c_loc(dt), &
           c_loc(nt)], zr)
      st(3) = blocks(vt, v, (2.4_dp, 0.0_dp), 1, 1, 15, 0, zb, r)
      e = 0
      do l = 1, 3, 2
        e = max(e, maxval(abs(z(:, :, l) - transpose(zr(:, :, l))))/ &
             max(maxval(abs(z(:, :, l))), maxval(abs(z(:, :, 1)))))
      end do
      do l = 1, 4
        e = max(e, maxval(abs(z(ct, cs, l) - zb(:, :, l)))/ &
             max(maxval(abs(zb(:, :, l))), maxval(abs(zb(:, :, 1)))))
      end do
      call check_lt(e, bound, trim(cls(i))//' pair, order-'//achar(48 + p)// &
           ' tables of 20 and 13 functions: L and K reciprocal, the RWG columns '// &
           'equal the built-in blocks', sum(st))
    end do

! Finished
    return
  end subroutine tables


!=========================================================================================
! The moments of order p of vt and v at k with the status st: A, B, C and D as the slices
! 1, 2 to 4, 5 and 6 to 8 of x, filled with f beforehand.

  subroutine moments_vt(v, k, p, order, x, st, f)
    implicit none

! Parameters
    real(dp), intent(in) :: v(9)
    complex(dp), value :: k
    integer, value :: p, order
    complex(dp), intent(out) :: x(:, :, :)
    integer, intent(out) :: st
    real(dp), value :: f

! Local variables
    complex(dp) :: w(10, 10, 8)

    w = f
    call moments(vt, v, p, k, 15, order, w, st)
    x = w(1:size(x, 1), 1:size(x, 1), :)

! Finished
    return
  end subroutine moments_vt


!=========================================================================================
! The blocks L, nL, K and nK of the triangles a and b at k = 2.4 as the slices of z, of
! the caller tables t of order p (fk, df and dnxf of a, then of b).

  integer function tblocks(a, b, p, t, z)
    implicit none

! Parameters
    real(dp), intent(in) :: a(9), b(9)
    integer, value :: p
    type(c_ptr), intent(in) :: t(6)
    complex(c_double_complex), contiguous, intent(inout), target :: z(:, :, :)

! Local variables
    real(dp), target :: i4(size(z, 1), size(z, 2), 2)

    tblocks = peakmom_eval_tested_pair(a, b, 2.4_dp, 0.0_dp, 0, 0, p, size(z, 1), &
         size(z, 2), t(1), t(2), t(3), t(4), t(5), t(6), 15, 0, c_loc(z(:, :, 1)), &
         c_loc(z(:, :, 2)), c_loc(z(:, :, 3)), c_loc(z(:, :, 4)), c_loc(i4(:, :, 1)), &
         c_loc(i4(:, :, 2)))

! Finished
    return
  end function tblocks


!=========================================================================================
! The potentials of order p of vt at k and five points (above the centroid at 0.1 and
! 0.002, above the middle of edge 3 at 0.01, beyond vertex 3 in the plane, 3 above the
! centroid) as the slices S, S' and grad S of y, the plane-wave moments in three
! directions in the first columns of slice 6, with the status st; y filled with f.

  subroutine potentials(p, k, y, st, f)
    implicit none

! Parameters
    integer, value :: p
    complex(dp), value :: k
    complex(dp), intent(out) :: y(:, :, :)
    integer, intent(out) :: st
    real(dp), value :: f

! Local variables
    real(dp), parameter :: d(3, 3) = reshape([0.0_dp, 0.0_dp, 1.0_dp, 0.36_dp, 0.48_dp, &
         0.8_dp, 1.0_dp, 0.0_dp, 0.0_dp], [3, 3])
    complex(dp) :: g(3, size(y, 1), 5)
    real(dp) :: q(3, 3), x(3, 5), n(3), c(3)
    integer :: i, st2

    q = tri(vt)
    n = tri_normal(q)
    c = sum(q, 2)/3
    x = reshape([c + 0.1_dp*n, c + 0.002_dp*n, (q(:, 1) + q(:, 2))/2 + 0.01_dp*n, &
         1.2_dp*q(:, 3) - 0.2_dp*c, c + 3*n], [3, 5])
    y = f
    g = f
    call pm_mom_point(q, p, k, x, opts(0), y(:, :, 1), y(:, :, 2), g, st)
    do i = 1, 3
      y(:, :, 2 + i) = g(i, :, :)
    end do
    y(:, 4:5, 6) = 0
    call pm_mom_pw(q, p, k, d, opts(0), y(:, 1:3, 6), st2)
    st = max(st, st2)

! Finished
    return
  end subroutine potentials


!=========================================================================================
! Caller tables of order p on the triangle v: function b is the sum over m = 0 to p of
! c (a.x)^m with c tangential, the RWG functions of v in the columns rc.

  subroutine fields(v, p, rc, f, df, dn)
    implicit none

! Parameters
    real(dp), intent(in) :: v(9)
    integer, value :: p
    integer, intent(in) :: rc(3)
    real(dp), intent(out) :: f(:, :, :), df(:, :), dn(:, :)

! Local variables
    real(dp) :: y(3, size(f, 2)), l(3, size(f, 2)), n(3), a(3), c(3), s(size(f, 2))
    type(pm_family) :: fam
    integer :: b, m, j

    y = nodes(v, p)
    l = nodes(eye, p)
    n = tri_normal(reshape(v, [3, 3]))
    f = 0
    df = 0
    dn = 0
    do b = 1, size(f, 3)
      do m = 0, p
        c = [sin(1.3_dp*b + 0.7_dp*m), cos(2.1_dp*b - m), sin(0.5_dp*b*m + 1)]
        c = c - dot_product(c, n)*n
        a = [cos(0.9_dp*b + m), sin(1.7_dp*m - b), cos(real(b*m, dp))]
        s = matmul(a, y)
        do j = 1, size(s)
          f(:, j, b) = f(:, j, b) + c*s(j)**m
        end do
        if (m.eq.0) cycle
        df(:, b) = df(:, b) + m*s**(m - 1)*dot_product(c, a)
        dn(:, b) = dn(:, b) + m*s**(m - 1)*dot_product(cross3(n, c), a)
      end do
    end do
    call pm_family_rwg(tri(v), .false., fam)
    do b = 1, 3
      f(:, :, rc(b)) = matmul(fam%fk(:, 1:3, b), l)
      df(:, rc(b)) = fam%df(1, b)
      dn(:, rc(b)) = fam%dnxf(1, b)
    end do

! Finished
    return
  end subroutine fields


!=========================================================================================
! The moments of order p - 1 contracted from x of order p, slice by slice.

  pure function contract(p, x) result(y)
    implicit none

! Parameters
    integer, value :: p
    complex(dp), intent(in) :: x(:, :, :)
    complex(dp) :: y(p*(p + 1)/2, p*(p + 1)/2, size(x, 3))

! Local variables
    real(dp) :: t(p*(p + 1)/2, (p + 1)*(p + 2)/2)
    integer :: f

    t = shrink(p)
    do f = 1, size(x, 3)
      y(:, :, f) = matmul(t, matmul(x(:, :, f), transpose(t)))
    end do

! Finished
    return
  end function contract


!=========================================================================================
! The shapes of order p - 1 at the nodes of order p: N_i = sum_j t(i, j) N'_j, the
! equispaced Lagrange shape of the multi-index a at the barycentric node x being the
! product over m of prod_(s < a_m) ((p - 1) x_m - s)/(s + 1).

  pure function shrink(p) result(t)
    implicit none

! Parameters
    integer, value :: p
    real(dp) :: t(p*(p + 1)/2, (p + 1)*(p + 2)/2)

! Local variables
    real(dp) :: a(3, p*(p + 1)/2), x(3, (p + 1)*(p + 2)/2)
    integer :: i, j, m, s

    a = (p - 1)*nodes(eye, p - 1)
    x = (p - 1)*nodes(eye, p)
    do j = 1, size(x, 2)
      do i = 1, size(a, 2)
        t(i, j) = 1
        do m = 1, 3
          do s = 0, nint(a(m, i)) - 1
            t(i, j) = t(i, j)*(x(m, j) - s)/(s + 1)
          end do
        end do
      end do
    end do

! Finished
    return
  end function shrink


!=========================================================================================
! The largest change of x from y over the families A, B, C and D, each in the 1-norm over
! its own, a null family (C of a coplanar pair) over that of A.

  pure function change(x, y) result(e)
    implicit none

! Parameters
    complex(dp), intent(in) :: x(:, :, :), y(:, :, :)
    real(dp) :: e

! Local variables
    real(dp) :: s
    integer :: f

    e = 0
    do f = 1, 4
      s = sum(abs(y(:, :, fam(1, f):fam(2, f))))
      if (s.eq.0) s = sum(abs(y(:, :, 1)))
      e = max(e, sum(abs(x(:, :, fam(1, f):fam(2, f)) - y(:, :, fam(1, f):fam(2, f))))/s)
    end do

! Finished
    return
  end function change


!=========================================================================================
! The largest distance between vt and v, that of two of their vertices.

  pure function reach(v) result(d)
    implicit none

! Parameters
    real(dp), intent(in) :: v(9)
    real(dp) :: d

! Local variables
    integer :: i, j

    d = 0
    do i = 0, 6, 3
      do j = 0, 6, 3
        d = max(d, norm2(vt(i + 1:i + 3) - v(j + 1:j + 3)))
      end do
    end do

! Finished
    return
  end function reach

end program test_convergence
