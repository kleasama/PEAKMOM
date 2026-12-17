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
  public :: two_over_pi, pio2_hi, pio2_lo, inv_ln2, ln2_hi, ln2_lo
  public :: pm_status_ok
  public :: pm_err_null_argument
  public :: pm_err_invalid_argument
  public :: pm_err_nonfinite_input
  public :: pm_err_degenerate_triangle

! Constant definitions
  integer, parameter :: dp = c_double
  real(dp), parameter :: pi4 = 16*atan(1.0_dp)
! Argument reduction of the libm-free exp and sin, cos: 2/pi, pi/2 and ln 2 in two parts.
  real(dp), parameter :: two_over_pi = 6.36619772367581382433e-01_dp
  real(dp), parameter :: pio2_hi = 1.57079632673412561417e+00_dp
  real(dp), parameter :: pio2_lo = 6.07710050650619224932e-11_dp
  real(dp), parameter :: inv_ln2 = 1.44269504088896338700_dp
  real(dp), parameter :: ln2_hi = 6.93147180369123816490e-01_dp
  real(dp), parameter :: ln2_lo = 1.90821492927058770002e-10_dp

! Status codes.
  integer, parameter :: pm_status_ok = 0
  integer, parameter :: pm_err_null_argument = 1
  integer, parameter :: pm_err_invalid_argument = 2
  integer, parameter :: pm_err_nonfinite_input = 3
  integer, parameter :: pm_err_degenerate_triangle = 4

end module pm_kinds
