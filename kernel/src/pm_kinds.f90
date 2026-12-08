! Kinds, status codes and constants.

module pm_kinds
! Constants
  use, intrinsic :: iso_c_binding, only: c_double

  implicit none

! Private by default.
  private

! Public entities.
  public :: dp
  public :: pi4
  public :: pm_status_ok
  public :: pm_err_null_argument
  public :: pm_err_invalid_argument
  public :: pm_err_nonfinite_input
  public :: pm_err_degenerate_triangle
  public :: pm_err_not_implemented

! Constant definitions
  integer, parameter :: dp = c_double
  real(dp), parameter :: pi4 = 16*atan(1.0_dp)

! Status codes.
  integer, parameter :: pm_status_ok = 0
  integer, parameter :: pm_err_null_argument = 1
  integer, parameter :: pm_err_invalid_argument = 2
  integer, parameter :: pm_err_nonfinite_input = 3
  integer, parameter :: pm_err_degenerate_triangle = 4
! Curved entry: class not yet ported.
  integer, parameter :: pm_err_not_implemented = 5

end module pm_kinds
