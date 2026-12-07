! Shared by the themed suites: the reference triangles, the partner of vt per pair class,
! the shape nodes, the failure count and the driver that runs the checks named on the
! command line, each from the default options.

module test_common
! Constants
  use, intrinsic :: iso_c_binding, only: c_double
  use pm_kinds, only: dp
! Interfaces
  use test_shim, only: peakmom_opts, peakmom_opts_default

  implicit none

! Declare all entities private by default.
  private

! Declare the public entities.
  public :: vt, vs, unit, cap, k
  public :: partner, nodes, check
  public :: run_checks

! Constant definitions
  real(c_double), parameter :: vt(9) = [0.1_dp, -0.2_dp, 0.3_dp, 1.2_dp, 0.1_dp, &
       0.25_dp, 0.35_dp, 0.9_dp, 0.6_dp]
  real(c_double), parameter :: vs(9) = [2.6_dp, 1.1_dp, -0.9_dp, 3.4_dp, 1.9_dp, &
       -1.0_dp, 2.9_dp, 1.2_dp, -0.1_dp]
  real(c_double), parameter :: unit(9) = [0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, &
       0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp]
  real(c_double), parameter :: cap(9) = [0.1_dp, 0.2_dp, 0.3_dp, 1.1_dp, 0.2_dp, &
       0.3_dp, 0.6_dp, 0.2_dp, 0.3000011_dp]
  real(c_double), parameter :: k = 3.0_dp

! Module variables
  integer :: nfail = 0

  abstract interface
    subroutine one_check(name, o)
      import :: peakmom_opts
      character(len=*), intent(in) :: name
      type(peakmom_opts), intent(inout) :: o
    end subroutine one_check
  end interface

contains

!=========================================================================================
! The partner of vt in the pair class cls: self (vertices rotated), edge, vertex,
! vertex_on_edge, vertex_on_face, piercing, overlap, near or far.

  function partner(cls) result(vc)
    implicit none

! Parameters
    character(len=*), intent(in) :: cls
    real(c_double) :: vc(9)

! Local variables
    real(dp) :: x(3)
    integer :: i

    select case (cls)
    case ('self')
      vc = [vt(4:9), vt(1:3)]
    case ('edge')
      vc = [vt(4:6), vt(1:3), 0.9_dp, -0.6_dp, -0.4_dp]
    case ('vertex')
      vc = [vt(1:3), vt(1:3) + [-0.9_dp, -0.2_dp, 0.3_dp], &
           vt(1:3) + [-0.4_dp, -0.9_dp, -0.2_dp]]
    case ('vertex_on_edge')
      x = 0.6_dp*vt(1:3) + 0.4_dp*vt(4:6)
      vc = [x, x + [0.2_dp, -0.6_dp, 0.4_dp], x + [-0.3_dp, -0.5_dp, 0.5_dp]]
    case ('vertex_on_face')
      x = 0.3_dp*vt(1:3) + 0.3_dp*vt(4:6) + 0.4_dp*vt(7:9)
      vc = [x, x + [0.5_dp, 0.1_dp, 0.6_dp], x + [-0.2_dp, 0.4_dp, 0.5_dp]]
    case ('piercing')
      x = (vt(1:3) + vt(4:6) + vt(7:9))/3
      vc = [x + [0.3_dp, 0.2_dp, -0.5_dp], x + [-0.4_dp, 0.1_dp, 0.6_dp], &
           x + [0.1_dp, -0.4_dp, 0.3_dp]]
    case ('overlap')
      vc = vt + 0.3_dp*[(vt(4:6) - vt(1:3), i = 1, 3)]
    case ('near')
      vc = vt + [([0.1_dp, 0.05_dp, 0.1_dp], i = 1, 3)]
    case ('far')
      vc = vt + [([3.0_dp, 0.4_dp, 0.7_dp], i = 1, 3)]
    case default
      error stop 'unknown pair class '//cls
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
! Runs one for every check named on the command line, from the default options, and stops
! with code 1 when a check failed.

  subroutine run_checks(one)
    implicit none

! Parameters
    procedure(one_check) :: one

! Local variables
    type(peakmom_opts) :: o
    character(len=64) :: name
    integer :: ic, st

    if (command_argument_count().eq.0) error stop 'name the checks to run'
    do ic = 1, command_argument_count()
      call get_command_argument(ic, name)
      st = peakmom_opts_default(o)
      call one(trim(name), o)
    end do
    if (nfail.gt.0) error stop 1

! Finished
    return
  end subroutine run_checks

end module test_common
