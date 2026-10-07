! Kinds, status codes and constants shared by the PEAKMOM modules.

module pm_kinds
! Constants
  use, intrinsic :: iso_c_binding, only: c_double

  implicit none

! Declare all entities private by default.
  private

! Declare the public entities.
  public :: dp
  public :: pi4
  public :: pm_status_ok
  public :: pm_err_null_argument
  public :: pm_err_invalid_argument
  public :: pm_err_nonfinite_input
  public :: pm_err_degenerate_triangle
  public :: pm_err_tolerance_not_met
  public :: pm_err_overlapping

! Constant definitions
  integer, parameter :: dp = c_double
  real(dp), parameter :: pi4 = 16*atan(1.0_dp)

! Status codes; with pm_err_tolerance_not_met the best values are still returned.
  integer, parameter :: pm_status_ok = 0
  integer, parameter :: pm_err_null_argument = 1
  integer, parameter :: pm_err_invalid_argument = 2
  integer, parameter :: pm_err_nonfinite_input = 3
  integer, parameter :: pm_err_degenerate_triangle = 4
  integer, parameter :: pm_err_tolerance_not_met = 5
  integer, parameter :: pm_err_overlapping = 6

end module pm_kinds
