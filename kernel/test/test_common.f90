! Shared by the themed suites: the reference triangles, the failure count and the driver
! that runs the checks named on the command line, each from the default options.

module test_common
! Constants
  use, intrinsic :: iso_c_binding, only: c_double
  use pm_kinds, only: dp
! Interfaces
  use pm_api, only: peakmom_opts, peakmom_opts_default

  implicit none

! Declare all entities private by default.
  private

! Declare the public entities.
  public :: vt, vs, unit, cap, k
  public :: check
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
