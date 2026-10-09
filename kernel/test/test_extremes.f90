! Geometric and electrical extremes: thin triangles (cap, needle and sliver of height 1e-3
! to 1e-9 over a unit base) in far, near, common-vertex and common-edge pairs against the
! point potentials integrated over them, the degeneracy limit 2A = 1e-12 d^2, coplanar
! overlaps by split additivity, a copy 1e-9 diam off against the self pair and the jump of
! the double layer, and the self pair at |k| diam 1e6 and 9.9e7 against its high-frequency
! expansion.  Runs the checks named on the command line, each from the default options.

program test_extremes
! Constants
  use, intrinsic :: iso_c_binding, only: c_double, c_double_complex, c_loc, c_null_ptr
  use pm_kinds, only: dp, pi4
! Interfaces
  use pm_geom, only: cross3, tri_normal
  use pm_quadrature, only: pm_gauss_1d
  use pm_api, only: peakmom_opts, peakmom_opts_default, peakmom_eval_moments_pair, &
       peakmom_eval_point_moments
  use test_common, only: vt, check, run_checks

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

    select case (name)
    case ('thin_cap', 'thin_needle', 'thin_sliver')
      call thin(name(6:), o)
    case ('degenerate_limit')
      call degenerate(o)
    case ('overlap_hexagram', 'overlap_nested')
      call overlap(name(9:), o)
    case ('parallel_copy')
      call parallel(o)
    case ('self_hf_1e6', 'self_hf_1e8')
      call self_hf(merge(1.0e6_dp, 9.9e7_dp, name.eq.'self_hf_1e6'), o)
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
! transposed, within 10 tol at status 0 and 10 est at status 5 of the truth.

  subroutine thin(kind, o)
    implicit none

! Parameters
    character(len=*), intent(in) :: kind
    type(peakmom_opts), intent(inout) :: o

! Local variables
    character(len=*), parameter :: cls(4) = ['far   ', 'near  ', 'vertex', 'edge  ']
    real(dp), parameter :: sv(9, 4) = reshape([0.2_dp, 0.1_dp, 3.0_dp, 1.1_dp, -0.2_dp, &
         3.2_dp, 0.4_dp, 0.8_dp, 3.4_dp, 0.1_dp, -0.3_dp, 0.2_dp, 0.9_dp, -0.2_dp, &
         0.25_dp, 0.5_dp, 0.5_dp, 0.3_dp, 0.0_dp, 0.0_dp, 0.0_dp, -0.6_dp, 0.3_dp, &
         0.5_dp, -0.2_dp, -0.7_dp, 0.4_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, &
         0.0_dp, 0.4_dp, -0.2_dp, 0.8_dp], [9, 4])
    complex(c_double_complex), target :: a(3, 3, 2)
    complex(dp) :: r(3, 3)
    real(dp) :: t(9), x, e, est(2)
    integer :: i, j, l, st(2), st0
    logical :: ok

    x = merge(0.5_dp, merge(1.0_dp, 0.3_dp, kind.eq.'needle'), kind.eq.'cap')
    do i = 1, size(cls)
      ok = .true.
      do j = 1, 3
        t = [0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, x, 10.0_dp**(-3*j), 0.0_dp]
        a = 1
        st(1) = peakmom_eval_moments_pair(t, sv(:, i), 2.4_dp, 0.0_dp, 1, 1, o, &
             c_loc(a(:, :, 1)), c_null_ptr, c_null_ptr, c_null_ptr, est(1))
        st(2) = peakmom_eval_moments_pair(sv(:, i), t, 2.4_dp, 0.0_dp, 1, 1, o, &
             c_loc(a(:, :, 2)), c_null_ptr, c_null_ptr, c_null_ptr, est(2))
        a(:, :, 2) = transpose(a(:, :, 2))
        call truth(t, sv(:, i), r, st0)
        ok = ok .and. st0.eq.0
        do l = 1, 2
          e = maxval(abs(a(:, :, l) - r))/maxval(abs(r))
          ok = ok .and. (st(l).eq.0 .and. e.le.10*o%tol .or. st(l).eq.5 .and. &
               e.le.10*est(l))
        end do
      end do
      call check(ok, kind//' of height 1e-3 to 1e-9, '//trim(cls(i))//' pair: A met '// &
           'or reported against the point potentials over the '//kind)
    end do

! Finished
    return
  end subroutine thin


!=========================================================================================
! r = int_t N_i S_j at k = 2.4, S_j the potentials of s by the point route at tol 1e-10
! with the status st: from vertex 1 of t, x = t1 + u ((1 - v) (t2 - t1) + v (t3 - t1)),
! Jacobian 2A u; u by Gauss-Legendre of 8 points on panels graded by 1/4 towards both
! ends, v of 6 points towards 0, the shared edge (within 1e-9 of a finer rule).

  subroutine truth(t, s, r, st)
    implicit none

! Parameters
    real(dp), intent(in) :: t(9), s(9)
    complex(dp), intent(out) :: r(3, 3)
    integer, intent(out) :: st

! Local variables
    real(dp), allocatable :: x(:, :), l(:, :), w(:), u(:), wu(:), v(:), wv(:)
    complex(c_double_complex), allocatable :: sj(:, :), sp(:, :), gs(:, :, :)
    real(dp) :: a2, est
    type(peakmom_opts) :: o
    integer :: iu, iv, n

    st = peakmom_opts_default(o)
    o%tol = 1.0e-10_dp
    call graded(8, .true., u, wu)
    call graded(6, .false., v, wv)
    n = size(u)*size(v)
    allocate (x(3, n), l(3, n), w(n), sj(3, n), sp(3, n), gs(3, 3, n))
    a2 = norm2(cross3(t(4:6) - t(1:3), t(7:9) - t(1:3)))
    n = 0
    do iv = 1, size(v)
      do iu = 1, size(u)
        n = n + 1
        l(:, n) = [1 - u(iu), u(iu)*(1 - v(iv)), u(iu)*v(iv)]
        x(:, n) = matmul(reshape(t, [3, 3]), l(:, n))
        w(n) = a2*u(iu)*wu(iu)*wv(iv)
      end do
    end do
    st = peakmom_eval_point_moments(s, 2.4_dp, 0.0_dp, 1, n, x, o, sj, sp, gs, est)
    r = matmul(l*spread(w, 1, 3), transpose(sj))

! Finished
    return
  end subroutine truth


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
! The cap over the unit base at height h, 2A = h d^2: h = 1.01e-12 evaluated in a self and
! a far pair (status 5, the estimate at its rounding floor eps d^2/2A of 2e-4 or above,
! A finite), h = 0.99e-12 degenerate in both (status 4).

  subroutine degenerate(o)
    implicit none

! Parameters
    type(peakmom_opts), intent(inout) :: o

! Local variables
    complex(c_double_complex), target :: a(3, 3, 2)
    real(dp) :: t(9), est(2)
    integer :: st(2, 2), i, j
    logical :: ok

    ok = .true.
    do i = 1, 2
      t = [0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.5_dp, &
           merge(1.01e-12_dp, 0.99e-12_dp, i.eq.1), 0.0_dp]
      do j = 1, 2
        st(j, i) = peakmom_eval_moments_pair(t, merge(t, t + 3, j.eq.1), 2.4_dp, 0.0_dp, &
             1, 1, o, c_loc(a(:, :, j)), c_null_ptr, c_null_ptr, c_null_ptr, est(j))
      end do
      if (i.eq.1) ok = all(st(:, 1).eq.5) .and. all(est.ge.1.0e-4_dp) .and. &
           all(abs(a).lt.huge(1.0_dp))
    end do
    call check(ok .and. all(st(:, 2).eq.4), 'cap of 2A = 1.01e-12 d^2 evaluated at '// &
         'its rounding floor, of 0.99e-12 d^2 degenerate')

! Finished
    return
  end subroutine degenerate


!=========================================================================================
! Coplanar overlaps of the unit equilateral triangle e: the hexagram (e and its point
! reflection in the centroid, six edge crossings, the most two triangles have) and a copy
! 0.1 its size turned by 90 degrees inside it.  A, B and C with the source split at its
! centroid, mapped through its shapes and summed, against those of the whole at tol 1e-6
! to 1e-10: within 10 times the largest of tol and the estimates.

  subroutine overlap(kind, o)
    implicit none

! Parameters
    character(len=*), intent(in) :: kind
    type(peakmom_opts), intent(inout) :: o

! Local variables
    real(dp), parameter :: e(3, 3) = reshape([0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, &
         0.0_dp, 0.5_dp, sqrt(0.75_dp), 0.0_dp], [3, 3])
    complex(c_double_complex), target :: x(3, 3, 5), y(3, 3, 5), z(3, 3, 5)
    real(dp) :: t(3, 3), s(3, 3), c(3), p(3, 3), est, er
    integer :: i, j, m, st
    logical :: ok

    c = sum(e, dim=2)/3
    t = e
    s = 2*spread(c, 2, 3) - e
    if (kind.eq.'nested') then
      s = e
      t = spread(c, 2, 3) + 0.1_dp*matmul(reshape([0.0_dp, 1.0_dp, 0.0_dp, -1.0_dp, &
           0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], [3, 3]), e - spread(c, 2, 3))
    end if
    c = sum(s, dim=2)/3
    ok = .true.
    do i = 3, 5
      o%tol = 10.0_dp**(-2*i)
      x = 1
      st = peakmom_eval_moments_pair(t, s, 2.4_dp, 0.0_dp, 1, 7, o, c_loc(x(:, :, 1)), &
           c_loc(x(:, :, 2)), c_loc(x(:, :, 5)), c_null_ptr, est)
      ok = ok .and. any(st.eq.[0, 5])
      er = max(o%tol, est)
      y = 0
      do m = 1, 3
        p = 0
        p(1, m) = 1
        p(2, mod(m, 3) + 1) = 1
        p(3, :) = 1/3.0_dp
        z = 2
        st = peakmom_eval_moments_pair(t, [s(:, m), s(:, mod(m, 3) + 1), c], 2.4_dp, &
             0.0_dp, 1, 7, o, c_loc(z(:, :, 1)), c_loc(z(:, :, 2)), c_loc(z(:, :, 5)), &
             c_null_ptr, est)
        ok = ok .and. any(st.eq.[0, 5])
        er = max(er, est)
        do j = 1, 5
          y(:, :, j) = y(:, :, j) + matmul(z(:, :, j), p)
        end do
      end do
      ok = ok .and. maxval(abs(y - x))/maxval(abs(x(:, :, 1:4))).le.10*er
    end do
    call check(ok, kind//' overlap: A, B and C of the source split at its centroid '// &
         'against the whole')

! Finished
    return
  end subroutine overlap


!=========================================================================================
! vt and its copy 1e-9 diam above and below it (the snap is 1e-10) at tol 1e-6 and 1e-8:
! A, B and D of the copy against those of the self pair, C against -M/2 and M/2, the jump
! of the double layer (M_ij = int N_i N_j): within 10 times the largest of tol and the
! estimates, each family at its own scale.

  subroutine parallel(o)
    implicit none

! Parameters
    type(peakmom_opts), intent(inout) :: o

! Local variables
    integer, parameter :: lo(3) = [1, 2, 6], hi(3) = [1, 4, 8]
    complex(c_double_complex), target :: x(3, 3, 8, -1:1)
    real(dp) :: v(3, 3), n(3), m(3, 3), est(-1:1), e
    integer :: i, j, f, st(-1:1)
    logical :: ok

    v = reshape(vt, [3, 3])
    n = 1.0e-9_dp*maxval(norm2(v - cshift(v, 1, 2), dim=1))*tri_normal(v)
    m = norm2(cross3(v(:, 2) - v(:, 1), v(:, 3) - v(:, 1)))/24* &
         reshape([2, 1, 1, 1, 2, 1, 1, 1, 2], [3, 3])
    ok = .true.
    do i = 3, 4
      o%tol = 10.0_dp**(-2*i)
      do j = -1, 1
        x(:, :, :, j) = j + 2
        st(j) = peakmom_eval_moments_pair(vt, vt + j*[n, n, n], 2.4_dp, 0.0_dp, 1, 15, &
             o, c_loc(x(:, :, 1, j)), c_loc(x(:, :, 2, j)), c_loc(x(:, :, 5, j)), &
             c_loc(x(:, :, 6, j)), est(j))
      end do
      do j = -1, 1, 2
        e = maxval(abs(x(:, :, 5, j) + j*m/2))/maxval(m/2)
        do f = 1, 3
          e = max(e, maxval(abs(x(:, :, lo(f):hi(f), j) - x(:, :, lo(f):hi(f), 0)))/ &
               maxval(abs(x(:, :, lo(f):hi(f), 0))))
        end do
        ok = ok .and. e.le.10*max(o%tol, maxval(est))
      end do
      ok = ok .and. all(st.eq.0 .or. st.eq.5)
    end do
    call check(ok, 'copy 1e-9 diam above and below: A, B and D of the self pair, C '// &
         'of the jump -M/2 and M/2')

! Finished
    return
  end subroutine parallel


!=========================================================================================
! The self pair of vt at |k| diam = kd, tol 1e-12, against i M/(2k) + E/(2 pi k^2), M_ij =
! int N_i N_j and E_ij its boundary integral, the terms of the radial integrals of e^(ikR)
! at R = 0: within 10 tol or 10 est and 10/(k diam)^2 (the remainder is 5.7/(k diam)^2).

  subroutine self_hf(kd, o)
    implicit none

! Parameters
    real(dp), value :: kd
    type(peakmom_opts), intent(inout) :: o

! Local variables
    complex(c_double_complex), target :: a(3, 3)
    real(dp) :: v(3, 3), m(3, 3), b(3, 3), k, est, e
    integer :: i, j, st

    o%tol = 1.0e-12_dp
    v = reshape(vt, [3, 3])
    k = kd/maxval(norm2(v - cshift(v, 1, 2), dim=1))
    m = norm2(cross3(v(:, 2) - v(:, 1), v(:, 3) - v(:, 1)))/24* &
         reshape([2, 1, 1, 1, 2, 1, 1, 1, 2], [3, 3])
    b = 0
    do i = 1, 3
      j = mod(i, 3) + 1
      b([i, j], [i, j]) = b([i, j], [i, j]) + norm2(v(:, j) - v(:, i))/6* &
           reshape([2, 1, 1, 2], [2, 2])
    end do
    a = 1
    st = peakmom_eval_moments_pair(vt, vt, k, 0.0_dp, 1, 1, o, c_loc(a), c_null_ptr, &
         c_null_ptr, c_null_ptr, est)
    e = maxval(abs(a - ((0, 1)*m/(2*k) + b/(pi4/2*k**2))))/maxval(abs(a))
    call check((st.eq.0 .and. e.le.10*o%tol + 10/kd**2 .or. st.eq.5 .and. &
         e.le.10*est + 10/kd**2), 'self pair at |k| diam '//trim(merge('1e6  ', '9.9e7', &
         kd.lt.1.0e7_dp))//': A against i M/(2k) + E/(2 pi k^2)')

! Finished
    return
  end subroutine self_hf

end program test_extremes
