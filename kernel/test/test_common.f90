! Shared by the themed suites: the reference triangles, the partner of vt per pair class,
! the shape nodes, the RWG blocks through the C ABI, the failure count and the driver that
! runs the checks named on the command line.

module test_common
! Constants
  use, intrinsic :: iso_c_binding, only: c_double, c_double_complex, c_loc, c_null_ptr
  use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
  use pm_kinds, only: dp
  use pm_geom, only: cross3
! Interfaces
  use pm_api, only: peakmom_eval_tested_pair, peakmom_eval_tested_pair_curved
  use pm_moments, only: pm_mom_pair
  use pm_cnear, only: pm_cnear_static, pm_cnear_nd, pm_cnear_gmax
  use pm_quadrature, only: pm_gauss_1d
  use pm_orders, only: pm_opts

  implicit none

! Declare all entities private by default.
  private

! Declare the public entities.
  public :: vt, vs, unit, k, cls, bound, kcr, kci, kc, fa, fb, fc, near_shift, &
       near_bulge
  public :: check, check_lt, check_eq
  public :: partner, nodes, rel, blocks, moments, opts, tri, area, mass
  public :: run_checks, cnodes, cblocks, blocks_close, moment_errors, shape_tables, &
       diameter

! Constant definitions
  real(c_double), parameter :: vt(9) = [0.1_dp, -0.2_dp, 0.3_dp, 1.2_dp, 0.1_dp, &
       0.25_dp, 0.35_dp, 0.9_dp, 0.6_dp]
  real(c_double), parameter :: vs(9) = [2.6_dp, 1.1_dp, -0.9_dp, 3.4_dp, 1.9_dp, &
       -1.0_dp, 2.9_dp, 1.2_dp, -0.1_dp]
  real(c_double), parameter :: unit(9) = [0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, &
       0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp]
  real(c_double), parameter :: k = 3.0_dp
! Target of the default orders.
  real(dp), parameter :: bound = 1.0e-6_dp
  character(len=6), parameter :: cls(5) = [character(len=6) :: 'self', 'edge', 'vertex', &
       'near', 'far']
! Curved suites.  Parts of kc as named constants: ifx 2026 reads %re, %im of a named
! constant as 0.
  real(dp), parameter :: kcr = 1.5_dp, kci = 0.3_dp
  complex(dp), parameter :: kc = (kcr, kci)
! Flat touching triangles: fa, edge neighbour fb, vertex neighbour fc.
  real(dp), parameter :: fa(9) = [0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.1_dp, &
       0.3_dp, 0.9_dp, 0.05_dp]
  real(dp), parameter :: fb(9) = [1.0_dp, 0.0_dp, 0.1_dp, 1.2_dp, 0.9_dp, -0.2_dp, &
       0.3_dp, 0.9_dp, 0.05_dp]
  real(dp), parameter :: fc(9) = [0.0_dp, 0.0_dp, 0.0_dp, -0.7_dp, 0.6_dp, 0.2_dp, &
       -0.5_dp, -0.6_dp, 0.1_dp]
! Near pair: source = test triangle moved by near_shift; mid-node shifts near_bulge.
  real(dp), parameter :: near_shift(3) = [0.1_dp, 0.05_dp, 0.2_dp]
  real(dp), parameter :: near_bulge(2) = [0.08_dp, 0.06_dp]

! Module variables
  integer :: nfail = 0

  abstract interface
    subroutine one_check(name)
      character(len=*), intent(in) :: name
    end subroutine one_check
  end interface

! Checks that print their numbers on a failure: one value or an array.
  interface check_lt
    module procedure check_lt_one, check_lt_all
  end interface check_lt
  interface check_eq
    module procedure check_eq_one, check_eq_all
  end interface check_eq

contains

!=========================================================================================
! The partner of vt in the pair class c: self (vertices rotated), edge, vertex, near or
! far.

  function partner(c) result(vc)
    implicit none

! Parameters
    character(len=*), intent(in) :: c
    real(c_double) :: vc(9)

! Local variables
    integer :: i

    select case (c)
    case ('self')
      vc = [vt(4:9), vt(1:3)]
    case ('edge')
      vc = [vt(4:6), vt(1:3), 0.9_dp, -0.6_dp, -0.4_dp]
    case ('vertex')
      vc = [vt(1:3), vt(1:3) + [-0.9_dp, -0.2_dp, 0.3_dp], &
           vt(1:3) + [-0.4_dp, -0.9_dp, -0.2_dp]]
    case ('near')
      vc = vt + [([0.1_dp, 0.05_dp, 0.1_dp], i = 1, 3)]
    case ('far')
      vc = vt + [([3.0_dp, 0.4_dp, 0.7_dp], i = 1, 3)]
    case default
      error stop 'unknown pair class '//c
    end select

! Finished
    return
  end function partner


!=========================================================================================
! The nodes of the shapes of order p on the triangle v: the vertices, the interior nodes
! of edge l = 1, 2, 3 from p_(l+1) to p_(l+2), the centroid at order 3.

  pure function nodes(v, p) result(y)
    implicit none

! Parameters
    real(dp), intent(in) :: v(9)
    integer, value :: p
    real(dp) :: y(3, (p + 1)*(p + 2)/2)

! Local variables
    real(dp) :: q(3, 3)
    integer :: l, j, i

    q = reshape(v, [3, 3])
    y(:, 1:3) = q
    i = 3
    do l = 1, 3
      do j = 1, p - 1
        i = i + 1
        y(:, i) = ((p - j)*q(:, mod(l, 3) + 1) + j*q(:, mod(l + 1, 3) + 1))/p
      end do
    end do
    if (p.eq.3) y(:, 10) = sum(q, 2)/3

! Finished
    return
  end function nodes


!=========================================================================================
! Prints the outcome of a check and counts a failure.

  subroutine check(ok, what)
    implicit none

! Parameters
    logical, value :: ok
    character(len=*), intent(in) :: what

    if (.not.ok) nfail = nfail + 1
    write (*, '(a,a)') merge('ok    ', 'FAIL  ', ok), what

! Finished
    return
  end subroutine check


!=========================================================================================
! Checks err < tol for every err (a NaN fails), the status st 0 and also true, where
! present; prints the largest error (NaN if there is one), the limit and st on a failure.

  subroutine check_lt_all(err, tol, what, st, also)
    implicit none

! Parameters
    real(dp), intent(in) :: err(:)
    real(dp), value :: tol
    character(len=*), intent(in) :: what
    integer, intent(in), optional :: st
    logical, intent(in), optional :: also

! Local variables
    real(dp) :: e
    logical :: ok

    e = maxval(err)
    if (any(ieee_is_nan(err))) e = sum(err)
    ok = all(err.lt.tol)
    if (present(st)) ok = ok .and. st.eq.0
    if (present(also)) ok = ok .and. also
    call check(ok, what)
    if (.not.ok) then
      write (*, '(6x,2(a,es10.3))') 'error ', e, ', limit ', tol
      if (present(st)) write (*, '(6x,a,i0)') 'status ', st
      if (present(also)) write (*, '(6x,a,l1)') 'second condition ', also
    end if

! Finished
    return
  end subroutine check_lt_all


!=========================================================================================
! check_lt_all for one error.

  subroutine check_lt_one(err, tol, what, st, also)
    implicit none

! Parameters
    real(dp), value :: err, tol
    character(len=*), intent(in) :: what
    integer, intent(in), optional :: st
    logical, intent(in), optional :: also

    call check_lt_all([err], tol, what, st, also)

! Finished
    return
  end subroutine check_lt_one


!=========================================================================================
! Checks got = want (status, class, orders); prints both on a failure.

  subroutine check_eq_all(got, want, what)
    implicit none

! Parameters
    integer, intent(in) :: got(:), want(:)
    character(len=*), intent(in) :: what

! Local variables
    logical :: ok

    ok = size(got).eq.size(want)
    if (ok) ok = all(got.eq.want)
    call check(ok, what)
    if (.not.ok) write (*, '(6x,a,*(i0,:,1x))') 'got ', got
    if (.not.ok) write (*, '(6x,a,*(i0,:,1x))') 'want ', want

! Finished
    return
  end subroutine check_eq_all


!=========================================================================================
! check_eq_all for one number.

  subroutine check_eq_one(got, want, what)
    implicit none

! Parameters
    integer, value :: got, want
    character(len=*), intent(in) :: what

    call check_eq_all([got], [want], what)

! Finished
    return
  end subroutine check_eq_one


!=========================================================================================
! The vertices v as columns.

  pure function tri(v) result(q)
    implicit none

! Parameters
    real(dp), intent(in) :: v(9)
    real(dp) :: q(3, 3)

    q = reshape(v, [3, 3])

! Finished
    return
  end function tri


!=========================================================================================
! The area of the triangle v.

  pure real(dp) function area(v)
    implicit none

! Parameters
    real(dp), intent(in) :: v(9)

    area = norm2(cross3(v(4:6) - v(1:3), v(7:9) - v(1:3)))/2

! Finished
    return
  end function area


!=========================================================================================
! The mass matrix M_ij = int N_i N_j of the order-1 shapes on the triangle v.

  pure function mass(v) result(m)
    implicit none

! Parameters
    real(dp), intent(in) :: v(9)
    real(dp) :: m(3, 3)

    m = area(v)/12*reshape([2, 1, 1, 1, 2, 1, 1, 1, 2], [3, 3])

! Finished
    return
  end function mass


!=========================================================================================
! Largest |x - y| over the largest |y| (pass arrays as [x], [y]); a NaN in x gives NaN.

  pure real(dp) function rel(x, y)
    implicit none

! Parameters
    complex(dp), intent(in) :: x(:), y(:)

    rel = maxval(abs(x - y))/maxval(abs(y))
    if (any(ieee_is_nan(abs(x)))) rel = sum(abs(x))

! Finished
    return
  end function rel


!=========================================================================================
! Status of the RWG blocks of u tested on v at k, families ft, fs (1 RWG, 2 n x RWG):
! z = L, nL, K, nK, r = identity terms of K, nK; ops sum of 1, 2, 4, 8; order 0 default.

  integer function blocks(u, v, k, ft, fs, ops, order, z, r)
    implicit none

! Parameters
    real(dp), intent(in) :: u(9), v(9)
    complex(dp), value :: k
    integer, value :: ft, fs, ops, order
    complex(c_double_complex), intent(inout), target :: z(3, 3, 4)
    real(c_double), intent(inout), target :: r(3, 3, 2)

    blocks = peakmom_eval_tested_pair(u, v, k%re, k%im, ft, fs, 1, 3, 3, c_null_ptr, &
         c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, ops, order, &
         c_loc(z(1, 1, 1)), c_loc(z(1, 1, 2)), c_loc(z(1, 1, 3)), c_loc(z(1, 1, 4)), &
         c_loc(r(1, 1, 1)), c_loc(r(1, 1, 2)))

! Finished
    return
  end function blocks


!=========================================================================================
! Status of the blocks of the curved pair xt, xs at kk through the C entry, as blocks;
! families fs (source), ft (test): 1 RWG, the default; 2 n x RWG.

  integer function cblocks(xt, xs, kk, ops, order, z, r, fs, ft)
    implicit none

! Parameters
    real(dp), intent(in) :: xt(3, 6), xs(3, 6)
    complex(dp), value :: kk
    integer, value :: ops, order
    complex(c_double_complex), intent(inout), target :: z(3, 3, 4)
    real(c_double), intent(inout), target :: r(3, 3, 2)
    integer, intent(in), optional :: fs, ft

! Local variables
    integer :: f, g

    f = 1
    g = 1
    if (present(fs)) f = fs
    if (present(ft)) g = ft
    cblocks = peakmom_eval_tested_pair_curved(xt, xs, kk%re, kk%im, g, f, 1, 3, 3, &
         c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, ops, order, c_loc(z(1, 1, 1)), &
         c_loc(z(1, 1, 2)), c_loc(z(1, 1, 3)), c_loc(z(1, 1, 4)), c_loc(r(1, 1, 1)), &
         c_loc(r(1, 1, 2)))

! Finished
    return
  end function cblocks


!=========================================================================================
! Options of the C ABI order: 0 the default table, else that order on every route.

  pure function opts(order) result(o)
    implicit none

! Parameters
    integer, value :: order
    type(pm_opts) :: o

    o%order = max(order, 0)

! Finished
    return
  end function opts


!=========================================================================================
! Status of the moments of order p of u, v at k: A, B (3), C, D (3) as the slices 1, 2 to
! 4, 5, 6 to 8 of x, those in parts (sum of 1, 2, 4, 8); order 0 default.

  subroutine moments(u, v, p, k, parts, order, x, st)
    implicit none

! Parameters
    real(dp), intent(in) :: u(9), v(9)
    integer, value :: p, parts, order
    complex(dp), value :: k
    complex(dp), intent(inout) :: x(10, 10, 8)
    integer, intent(out) :: st

    call pm_mom_pair(tri(u), tri(v), p, k, parts, opts(order), x(:, :, 1), &
         x(:, :, 2:4), x(:, :, 5), x(:, :, 6:8), st)

! Finished
    return
  end subroutine moments


!=========================================================================================
! Nodes (3, 6) of the triangle v: vertices, then the mid node of the edge opposite vertex
! l, moved by b along the unit normal.

  pure function cnodes(v, b) result(x)
    implicit none

! Parameters
    real(dp), intent(in) :: v(9)
    real(dp), value :: b
    real(dp) :: x(3, 6)

! Local variables
    real(dp) :: n(3)
    integer :: l

    x(:, 1:3) = reshape(v, [3, 3])
    n = cross3(x(:, 2) - x(:, 1), x(:, 3) - x(:, 1))
    n = n/norm2(n)
    do l = 1, 3
      x(:, 3 + l) = (x(:, mod(l, 3) + 1) + x(:, mod(l + 1, 3) + 1))/2 + b*n
    end do

! Finished
    return
  end function cnodes


!=========================================================================================
! Checks status st 0 and the blocks L, nL, K, nK of z against zr: for each, largest
! |z - zr| below tol times the larger of the largest |zr| of the block (not when lonly is
! present) and floor times the largest |L|.

  subroutine blocks_close(st, z, zr, tol, floor, what, lonly)
    implicit none

! Parameters
    integer, value :: st
    complex(dp), intent(in) :: z(:, :, :), zr(:, :, :)
    real(dp), value :: tol, floor
    character(len=*), intent(in) :: what
    logical, intent(in), optional :: lonly

! Local variables
    real(dp) :: sc
    integer :: op

    do op = 1, 4
      sc = floor*maxval(abs(zr(:, :, 1)))
      if (.not.present(lonly)) sc = max(sc, maxval(abs(zr(:, :, op))))
      call check_lt([abs(z(:, :, op) - zr(:, :, op))]/sc, tol, &
           what//': '//'L nLK nK'(2*op - 1:2*op), st)
    end do

! Finished
    return
  end subroutine blocks_close


!=========================================================================================
! Largest error of the static moments M^d_ab of the triangle pv (2, 3) seen from a point
! at height hw, degrees lo <= a + b <= hi of each d, against a composite Gauss rule (np x
! np cells, ng points), relative to the largest moment of the d.

  function moment_errors(pv, hw, lo, hi, np, ng) result(e)
    implicit none

! Parameters
    real(dp), intent(in) :: pv(2, 3)
    real(dp), value :: hw
    integer, intent(in) :: lo(0:pm_cnear_nd), hi(0:pm_cnear_nd)
    integer, value :: np, ng
    real(dp) :: e(0:pm_cnear_nd)

! Local variables
    real(dp) :: md(0:pm_cnear_gmax, 0:pm_cnear_gmax, 0:pm_cnear_nd)
    real(dp) :: mq(0:pm_cnear_gmax, 0:pm_cnear_gmax, 0:pm_cnear_nd)
    real(dp) :: g(ng), gw(ng), s(2), u, v, wq, rr, big, jac
    real(dp) :: p1(0:pm_cnear_gmax), p2(0:pm_cnear_gmax)
    integer :: iu, iv, i, j, id, a, b, st

    call pm_cnear_static(pv, hw, lo, hi, md)
    call pm_gauss_1d(ng, g, gw, st)
    jac = abs((pv(1, 2) - pv(1, 1))*(pv(2, 3) - pv(2, 1)) - (pv(2, 2) - pv(2, 1))* &
         (pv(1, 3) - pv(1, 1)))
    mq = 0
    p1(0) = 1
    p2(0) = 1
    do iu = 1, np
      do iv = 1, np
        do i = 1, ng
          do j = 1, ng
            u = (iu - 1 + g(i))/np
            v = (iv - 1 + g(j))/np
            s = pv(:, 1) + u*(1 - v)*(pv(:, 2) - pv(:, 1)) + u*v*(pv(:, 3) - pv(:, 1))
            wq = jac*u*gw(i)*gw(j)/np**2
            rr = sqrt(hw**2 + s(1)**2 + s(2)**2)
            do a = 1, maxval(hi)
              p1(a) = p1(a - 1)*s(1)
              p2(a) = p2(a - 1)*s(2)
            end do
            do id = 0, pm_cnear_nd
              do a = 0, hi(id)
                do b = max(lo(id) - a, 0), hi(id) - a
                  mq(a, b, id) = mq(a, b, id) + wq*p1(a)*p2(b)*rr**(2*id - 11)
                end do
              end do
            end do
          end do
        end do
      end do
    end do
    e = 0
    do id = 0, pm_cnear_nd
      big = 0
      do a = 0, hi(id)
        do b = max(lo(id) - a, 0), hi(id) - a
          e(id) = max(e(id), abs(md(a, b, id) - mq(a, b, id)))
          big = max(big, abs(mq(a, b, id)))
        end do
      end do
      if (big.gt.0.0_dp) e(id) = e(id)/big
    end do

! Finished
    return
  end function moment_errors


!=========================================================================================
! Reference tables of order p for nbf functions: fh (2, m, nbf), dh (m, nbf), phase s.

  pure subroutine shape_tables(p, nbf, s, fh, dh)
    implicit none

! Parameters
    integer, value :: p, nbf
    real(dp), value :: s
    real(dp), intent(out) :: fh(:, :, :), dh(:, :)

! Local variables
    integer :: a, j

    do a = 1, nbf
      do j = 1, (p + 1)*(p + 2)/2
        fh(:, j, a) = [sin(1.3_dp*j + 0.7_dp*a + s), cos(0.9_dp*j - 1.1_dp*a + s)]
        dh(j, a) = sin(0.4_dp*j*a + s)
      end do
    end do

! Finished
    return
  end subroutine shape_tables


!=========================================================================================
! Larger chord diameter (largest vertex distance) of the curved triangles xt, xs.

  pure real(dp) function diameter(xt, xs)
    implicit none

! Parameters
    real(dp), intent(in) :: xt(3, 6), xs(3, 6)

! Local variables
    integer :: i, j

    diameter = 0
    do i = 1, 3
      do j = 1, 3
        diameter = max(diameter, norm2(xt(:, i) - xt(:, j)), norm2(xs(:, i) - xs(:, j)))
      end do
    end do

! Finished
    return
  end function diameter


!=========================================================================================
! Calls one for every check named on the command line; stops with code 1 when a check
! failed.

  subroutine run_checks(one)
    implicit none

! Parameters
    procedure(one_check) :: one

! Local variables
    character(len=64) :: name
    integer :: ic

    if (command_argument_count().eq.0) error stop 'name the checks to run'
    do ic = 1, command_argument_count()
      call get_command_argument(ic, name)
      call one(trim(name))
    end do
    if (nfail.gt.0) error stop 1

! Finished
    return
  end subroutine run_checks

end module test_common
