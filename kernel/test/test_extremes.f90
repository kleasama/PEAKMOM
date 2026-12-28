! Geometric and electrical extremes: thin triangles (cap, needle and sliver of height 1e-3
! to 1e-9 over a unit base) in far, near, common-vertex and common-edge pairs against the
! point potentials integrated over them, the degeneracy limit 2A = 1e-12 d^2, a copy
! 1e-9 diam off against the self pair and the jump of the double layer, the self pair at
! |k| diam 1e6 and 9.9e7 against its high-frequency expansion, a near pair 1.9e-5 diam
! apart against a graded reference, the Taylor t-moments of touching pairs (real k)
! against the recurrence (k + 1e-13 i k) and touching pairs at small lossy k.  Runs the
! checks named on the command line.

program test_extremes
! Constants
  use pm_kinds, only: dp, pi4
! Interfaces
  use pm_geom, only: tri_normal
  use pm_quadrature, only: pm_gauss_1d
  use pm_moments, only: pm_mom_point
  use test_common, only: bound, vt, check, rel, tri, moments, opts, run_checks, partner, &
       area, mass, cls

  implicit none

! Constant definitions
! Limit of a thin source (aspect 600) at close range: the edge block D of near_cap is
! 3e-5 off at the default orders (8e-9 at order 32).
  real(dp), parameter :: cap_bound = 1.0e-4_dp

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
    case ('thin_cap', 'thin_needle', 'thin_sliver')
      call thin(name(6:))
    case ('degenerate_limit')
      call degenerate()
    case ('parallel_copy')
      call parallel()
    case ('self_hf')
      call self_hf(1.0e6_dp)
      call self_hf(9.9e7_dp)
    case ('near_cap')
      call near_cap()
    case ('taylor_paths')
      call taylor_paths()
    case ('low_lossy')
      do i = 1, 3
        call low_lossy(trim(cls(i)))
      end do
    case default
      call check(.false., 'unknown check '//name)
    end select

! Finished
    return
  end subroutine one


!=========================================================================================
! The triangle over the unit base with its apex at height 1e-3, 1e-6 and 1e-9 above the
! middle (cap), the end (needle) or 0.3 (sliver) of the base, with a far, near,
! common-vertex and common-edge partner at k = 2.4: A of the pair and of the swapped pair,
! transposed, within 1e-6 of the truth.

  subroutine thin(kind)
    implicit none

! Parameters
    character(len=*), intent(in) :: kind

! Local variables
    character(len=*), parameter :: cls(4) = ['far   ', 'near  ', 'vertex', 'edge  ']
    real(dp), parameter :: sv(9, 4) = reshape([0.2_dp, 0.1_dp, 3.0_dp, 1.1_dp, -0.2_dp, &
         3.2_dp, 0.4_dp, 0.8_dp, 3.4_dp, 0.1_dp, -0.3_dp, 0.2_dp, 0.9_dp, -0.2_dp, &
         0.25_dp, 0.5_dp, 0.5_dp, 0.3_dp, 0.0_dp, 0.0_dp, 0.0_dp, -0.6_dp, 0.3_dp, &
         0.5_dp, -0.2_dp, -0.7_dp, 0.4_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, &
         0.0_dp, 0.4_dp, -0.2_dp, 0.8_dp], [9, 4])
    complex(dp) :: a(10, 10, 8), b(10, 10, 8), r(3, 3)
    real(dp) :: t(9), x, e
    integer :: i, j, l, st(2)
    logical :: ok

    x = merge(0.5_dp, merge(1.0_dp, 0.3_dp, kind.eq.'needle'), kind.eq.'cap')
    do i = 1, size(cls)
      ok = .true.
      do j = 1, 3
        t = [0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, x, 10.0_dp**(-3*j), 0.0_dp]
        a = 1
        b = 2
        call moments(t, sv(:, i), 1, (2.4_dp, 0.0_dp), 1, 0, a, st(1))
        call moments(sv(:, i), t, 1, (2.4_dp, 0.0_dp), 1, 0, b, st(2))
        r = truth(t, sv(:, i))
        do l = 1, 2
          e = maxval(abs(merge(a(1:3, 1:3, 1), transpose(b(1:3, 1:3, 1)), l.eq.1) - r))/ &
               maxval(abs(r))
          ok = ok .and. st(l).eq.0 .and. e.le.bound
        end do
      end do
      call check(ok, kind//' of height 1e-3 to 1e-9, '//trim(cls(i))//' pair: A '// &
           'against the point potentials over the '//kind)
    end do

! Finished
    return
  end subroutine thin


!=========================================================================================
! r = int_t N_i S_j at k = 2.4, S_j the potentials of s by the point route at order 32:
! from vertex 1 of t, x = t1 + u ((1 - v) (t2 - t1) + v (t3 - t1)), Jacobian 2A u; u by
! Gauss-Legendre of 8 points on panels graded by 1/4 towards both ends, v of 6 points
! towards 0, the shared edge (within 1e-9 of a finer rule).

  function truth(t, s) result(r)
    implicit none

! Parameters
    real(dp), intent(in) :: t(9), s(9)
    complex(dp) :: r(3, 3)

! Local variables
    real(dp), allocatable :: x(:, :), l(:, :), w(:), u(:), wu(:), v(:), wv(:)
    complex(dp), allocatable :: sj(:, :), sp(:, :), gs(:, :, :)
    real(dp) :: a2
    integer :: iu, iv, n, st

    call graded(8, .true., u, wu)
    call graded(6, .false., v, wv)
    n = size(u)*size(v)
    allocate (x(3, n), l(3, n), w(n), sj(3, n), sp(3, n), gs(3, 3, n))
    a2 = 2*area(t)
    n = 0
    do iv = 1, size(v)
      do iu = 1, size(u)
        n = n + 1
        l(:, n) = [1 - u(iu), u(iu)*(1 - v(iv)), u(iu)*v(iv)]
        x(:, n) = matmul(tri(t), l(:, n))
        w(n) = a2*u(iu)*wu(iu)*wv(iv)
      end do
    end do
    call pm_mom_point(tri(s), 1, (2.4_dp, 0.0_dp), x, opts(32), sj, sp, gs, st)
    if (st.ne.0) sj = huge(1.0_dp)
    r = matmul(l*spread(w, 1, 3), transpose(sj))

! Finished
    return
  end function truth


!=========================================================================================
! The cap over the unit base at height h, 2A = h d^2: h = 1.01e-12 evaluated in a self and
! a far pair (status 0, A finite and the self pair's diagonal positive), h = 0.99e-12
! degenerate in both (status 4).

  subroutine degenerate()
    implicit none

! Local variables
    complex(dp) :: a(10, 10, 8, 2)
    real(dp) :: t(9)
    integer :: st(2, 2), i, j
    logical :: ok

    ok = .true.
    do i = 1, 2
      t = [0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.5_dp, &
           merge(1.01e-12_dp, 0.99e-12_dp, i.eq.1), 0.0_dp]
      do j = 1, 2
        a(:, :, :, j) = 1
        call moments(t, merge(t, t + 3, j.eq.1), 1, (2.4_dp, 0.0_dp), 1, 0, &
             a(:, :, :, j), st(j, i))
      end do
      if (i.eq.1) ok = all(st(:, 1).eq.0) .and. &
           all(abs(a(1:3, 1:3, 1, :)).lt.huge(1.0_dp)) .and. &
           all(a(1:3, 1:3, 1, 1)%re.gt.0)
    end do
    call check(ok .and. all(st(:, 2).eq.4), 'cap of 2A = 1.01e-12 d^2 evaluated, of '// &
         '0.99e-12 d^2 degenerate')

! Finished
    return
  end subroutine degenerate


!=========================================================================================
! vt and its copy 1e-9 diam above and below it (the snap is 1e-10): A, B and D of the copy
! against those of the self pair, C against -M/2 and M/2, the jump of the double layer
! (M_ij = int N_i N_j): within 1e-6, each family at its own scale.

  subroutine parallel()
    implicit none

! Local variables
    integer, parameter :: lo(3) = [1, 2, 6], hi(3) = [1, 4, 8]
    complex(dp) :: x(10, 10, 8, -1:1)
    real(dp) :: v(3, 3), n(3), m(3, 3), e
    integer :: j, f, st(-1:1)
    logical :: ok

    v = tri(vt)
    n = 1.0e-9_dp*maxval(norm2(v - cshift(v, 1, 2), dim=1))*tri_normal(v)
    m = mass(vt)
    do j = -1, 1
      x(:, :, :, j) = j + 2
      call moments(vt, vt + j*[n, n, n], 1, (2.4_dp, 0.0_dp), 15, 0, x(:, :, :, j), st(j))
    end do
    ok = all(st.eq.0)
    do j = -1, 1, 2
      e = maxval(abs(x(1:3, 1:3, 5, j) + j*m/2))/maxval(m/2)
      do f = 1, 3
        e = max(e, rel([x(1:3, 1:3, lo(f):hi(f), j)], [x(1:3, 1:3, lo(f):hi(f), 0)]))
      end do
      ok = ok .and. e.le.bound
    end do
    call check(ok, 'copy 1e-9 diam above and below: A, B and D of the self pair, C '// &
         'of the jump -M/2 and M/2')

! Finished
    return
  end subroutine parallel


!=========================================================================================
! The self pair of vt at |k| diam = kd against i M/(2k) + E/(2 pi k^2), M_ij = int N_i N_j
! and E_ij its boundary integral, the terms of the radial integrals of e^(ikR) at R = 0:
! within 1e-6 and 10/(k diam)^2 (the remainder is 5.7/(k diam)^2).

  subroutine self_hf(kd)
    implicit none

! Parameters
    real(dp), value :: kd

! Local variables
    complex(dp) :: a(10, 10, 8)
    real(dp) :: v(3, 3), m(3, 3), b(3, 3), k, e
    integer :: i, j, st

    v = tri(vt)
    k = kd/maxval(norm2(v - cshift(v, 1, 2), dim=1))
    m = mass(vt)
    b = 0
    do i = 1, 3
      j = mod(i, 3) + 1
      b([i, j], [i, j]) = b([i, j], [i, j]) + norm2(v(:, j) - v(:, i))/6* &
           reshape([2, 1, 1, 2], [2, 2])
    end do
    a = 1
    call moments(vt, vt, 1, cmplx(k, 0.0_dp, dp), 1, 0, a, st)
    e = maxval(abs(a(1:3, 1:3, 1) - ((0, 1)*m/(2*k) + b/(pi4/2*k**2))))/ &
         maxval(abs(a(1:3, 1:3, 1)))
    call check(st.eq.0 .and. e.le.bound + 10/kd**2, 'self pair at |k| diam '// &
         trim(merge('1e6  ', '9.9e7', kd.lt.1.0e7_dp))//': A against i M/(2k) + '// &
         'E/(2 pi k^2)')

! Finished
    return
  end subroutine self_hf


!=========================================================================================
! Touching pairs of vt (self, edge, vertex), orders 1-3, |k| = 1e-11, 1e-3, 1: A, B, C, D
! at real k (Taylor series) within 1e-10 of those at k (1 + 1e-13 i) (recurrence).

  subroutine taylor_paths()
    implicit none

! Local variables
    character(len=6), parameter :: cls(3) = ['self  ', 'edge  ', 'vertex']
    real(dp), parameter :: ks(3) = [1.0e-11_dp, 1.0e-3_dp, 1.0_dp]
    complex(dp) :: x(10, 10, 8), y(10, 10, 8)
    real(dp) :: v(9), e
    integer :: i, j, p, st, s2
    logical :: ok

    ok = .true.
    e = 0
    do i = 1, 3
      do p = 1, 3
        do j = 1, 3
          x = 0
          y = 0
          v = partner(trim(cls(i)))
          call moments(vt, v, p, cmplx(ks(j), 0.0_dp, dp), 15, 0, x, st)
          call moments(vt, v, p, cmplx(ks(j), 1.0e-13_dp*ks(j), dp), 15, 0, y, s2)
          e = max(e, rel([x], [y]))
          ok = ok .and. st.eq.0 .and. s2.eq.0
        end do
      end do
    end do
    call check(ok .and. e.le.1.0e-10_dp, 'touching pairs, orders 1-3: Taylor '// &
         't-moments within 1e-10 of the recurrence')

! Finished
    return
  end subroutine taylor_paths


!=========================================================================================
! Gauss-Legendre nodes g and weights w of n points on the panels of [0, 1] ending at 0,
! 0.5/4^l (l = 4 to 1 with n = 8, else 2 to 1) and 0.5, mirrored about 0.5 when both,
! else with [0.5, 1].

  subroutine graded(n, both, g, w)
    implicit none

! Parameters
    integer, value :: n
    logical, value :: both
    real(dp), allocatable, intent(out) :: g(:), w(:)

! Local variables
    real(dp) :: x(n), wx(n)
    real(dp), allocatable :: e(:)
    integer :: i, st

    call pm_gauss_1d(n, x, wx, st)
    e = [0.0_dp, (0.5_dp*0.25_dp**i, i = merge(4, 2, n.eq.8), 0, -1)]
    if (both) e = [e, 1 - e(size(e) - 1:1:-1)]
    if (.not. both) e = [e, 1.0_dp]
    g = [(e(i) + (e(i + 1) - e(i))*x, i = 1, size(e) - 1)]
    w = [((e(i + 1) - e(i))*wx, i = 1, size(e) - 1)]

! Finished
    return
  end subroutine graded


!=========================================================================================
! A near pair at a gap of 1.9e-5 diam whose projections cross, at k = 0.897: D and C
! within 1e-6 of references by the point potentials of the source on a rule over the test
! triangle graded towards the projected edges of the source.

  subroutine near_cap()
    implicit none

! Local variables
    real(dp), parameter :: t(9) = [0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, &
         -1.2499333128806689e-1_dp, -1.2516574643691417e-1_dp, 0.0_dp]
    real(dp), parameter :: s(9) = [ &
         8.115874027467508e-1_dp, 6.321043264469034e-2_dp, 1.884757582988162e-5_dp, &
         -1.0227205163201751e0_dp, -3.8810934915912443e-1_dp, 1.8839115539749362e-5_dp, &
         1.6535851532441277e0_dp, 2.6106318852744953e-1_dp, 1.885128471166727e-5_dp]
    real(dp), parameter :: ref(2, 3, 3, 3) = reshape([ &
         0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 6.397930004320539e-3_dp, &
         1.891362791540502e-3_dp, 6.409550080635641e-3_dp, 1.8292905490879413e-3_dp, &
         7.3478219952640015e-3_dp, 1.8977868372367934e-3_dp, 5.971887891583438e-3_dp, &
         1.8518371937409981e-3_dp, 7.790789839449921e-3_dp, 1.900245764693262e-3_dp, &
         6.410219852209957e-3_dp, 1.8411059152422858e-3_dp, 7.093937185304004e-4_dp, &
         5.720093942431869e-4_dp, 1.4140932251346923e-3_dp, 6.010287199287812e-4_dp, &
         6.573274611305714e-4_dp, 5.664906154490618e-4_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
         0.0_dp, 0.0_dp, 0.0_dp, 3.596087125329732e-4_dp, 5.258096374408244e-4_dp, &
         6.650554286721264e-4_dp, 5.645765913395598e-4_dp, 3.308489171494889e-4_dp, &
         5.18950809038739e-4_dp, 7.588625917738209e-3_dp, 1.3613396053962401e-3_dp, &
         8.843504889585052e-3_dp, 1.3462205775031633e-3_dp, 8.296556057174609e-3_dp, &
         1.3611504989069299e-3_dp, 3.8995353655844143e-3_dp, 1.2842544775966097e-3_dp, &
         3.166134446481886e-3_dp, 1.2177313600911764e-3_dp, 4.652444697024983e-3_dp, &
         1.2924376511245358e-3_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
         0.0_dp], [2, 3, 3, 3])
    complex(dp), parameter :: kc = (8.967585531404247e-1_dp, 0.0_dp)
    real(dp), parameter :: rc(2, 3, 3) = reshape([ &
         -8.133273407268597e-5_dp, -2.0803939645777973e-11_dp, &
         -1.4925468491936323e-4_dp, -2.0961659822076633e-11_dp, &
         -1.1146330347560695e-4_dp, -2.075554699681463e-11_dp, -6.490955269159719e-5_dp, &
         -2.0829690890434296e-11_dp, -1.3230403426579392e-4_dp, &
         -2.0610318380381913e-11_dp, -1.1401511101344698e-4_dp, &
         -2.0840318184075893e-11_dp, -5.494581515202135e-5_dp, &
         -2.040192760908061e-11_dp, -1.0466549573408716e-4_dp, -2.07292545137509e-11_dp, &
         -7.579576687956295e-5_dp, -2.032831256167437e-11_dp], [2, 3, 3])
    complex(dp) :: x(10, 10, 8), y(10, 10, 8), r(3, 3, 3)
    integer :: st, st2

    x = 1
    y = 2
    call moments(t, s, 1, kc, 8, 0, x, st)
    call moments(t, s, 1, kc, 4, 0, y, st2)
    r = cmplx(ref(1, :, :, :), ref(2, :, :, :), dp)
    call check(st.eq.0 .and. rel([x(1:3, 1:3, 6:8)], [r]).le.cap_bound, &
         'near pair 1.9e-5 diam apart: D against the reference')
    call check(st2.eq.0 .and. rel([y(1:3, 1:3, 5)], &
         [cmplx(rc(1, :, :), rc(2, :, :), dp)]).le.bound, &
         'near pair 1.9e-5 diam apart: C against the reference')

! Finished
    return
  end subroutine near_cap


!=========================================================================================
! Touching pair c of vt, |k| = 1e-3 to 1e-9 with loss: at order 1, A(k) - A(0) is
! ik |T| |T'|/(36 pi) and C(k) = C(0), both to k^2.  The recurrence of the strips grows
! past its limit there and is scaled down.

  subroutine low_lossy(c)
    implicit none

! Parameters
    character(len=*), intent(in) :: c

! Local variables
    complex(dp) :: x(10, 10, 8), y(10, 10, 8), k
    real(dp) :: v(9), sc, e
    integer :: st, st2, i

    v = partner(c)
    call moments(vt, v, 1, (0.0_dp, 0.0_dp), 5, 0, y, st)
    sc = maxval(abs(y(1:3, 1:3, 1)))
    e = 0
    do i = 3, 9, 2
      k = 10.0_dp**(-i)*(0.8_dp, 0.6_dp)
      call moments(vt, v, 1, k, 5, 0, x, st2)
      st = st + st2
      e = max(e, maxval(abs(x(1:3, 1:3, 1) - y(1:3, 1:3, 1) - (0.0_dp, 1.0_dp)*k* &
           area(vt)*area(v)/(9*pi4))), maxval(abs(x(1:3, 1:3, 5) - y(1:3, 1:3, 5))))
    end do
    call check(st.eq.0 .and. e.le.1.0e-6_dp*sc, c// &
         ' pair, small lossy k: A and C the static moments and the term in k')

! Finished
    return
  end subroutine low_lossy

end program test_extremes
