! Curved (6-node) triangle with its functions (family): map y(u) = sum_m c_m u^m,
! f dS = J fh du, div f dS = dh du; common vertices of a touching pair.  Handbook
! sec:cv-geom.

module pm_cmap
! Constants
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use pm_kinds, only: dp, pm_status_ok, pm_err_invalid_argument, pm_err_nonfinite_input
! Interfaces
  use pm_shapes, only: pm_max_shapes
  use pm_geom, only: tri_check
  use pm_compose, only: pm_max_bf
  use pm_cnear, only: pm_cnear_monomials

  implicit none

! Private by default.
  private

! Public entities.
  public :: pm_cfamily, pm_cfamily_set, pm_cfamily_rotate
  public :: pm_cpoint, local_orders

! Type definitions
! Degree-p family on one triangle: map c (1, u, v, u^2, uv, v^2), nodal tables fh, dh,
! chord diameter dm, vertices v; rot: functions n x f, fm monomials of fh.
  type pm_cfamily
    integer :: p = 0, nbf = 0
    logical :: rot = .false.
    real(dp) :: c(3, 6), dm, v(3, 3)
    real(dp) :: fh(2, pm_max_shapes, pm_max_bf), dh(pm_max_shapes, pm_max_bf)
    real(dp) :: fm(pm_max_bf, pm_max_shapes, 2)
  end type pm_cfamily

contains

!=========================================================================================
! Family on nodes x (vertices, then mid nodes opposite each vertex).  rwg: fh_a =
! l_a (u - u_a), dh = 2 l_a (l_a chord of edge a); else caller tables fh, dh.

  pure subroutine pm_cfamily_set(x, p, nbf, rwg, fh, dh, fam, status)
    implicit none

! Parameters
    real(dp), intent(in) :: x(3, 6)
    integer, value :: p, nbf
    logical, value :: rwg
    real(dp), intent(in) :: fh(:, :, :), dh(:, :)
    type(pm_cfamily), intent(out) :: fam
    integer, intent(out) :: status

! Local variables
    real(dp), parameter :: uv(2, 3) = reshape([0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, &
         1.0_dp], [2, 3])
    real(dp) :: l, cond
    integer :: m, a, j

    status = pm_err_invalid_argument
    if (p.lt.1 .or. p.gt.3 .or. nbf.lt.1 .or. nbf.gt.pm_max_bf) return
    if (rwg .and. (p.ne.1 .or. nbf.ne.3)) return
    status = pm_err_nonfinite_input
    if (.not.all(ieee_is_finite(x))) return
    call tri_check(x(:, 1:3), fam%dm, cond, status)
    if (status.ne.pm_status_ok) return
    m = (p + 1)*(p + 2)/2
    fam%p = p
    fam%nbf = nbf
    fam%v = x(:, 1:3)
    fam%c(:, 1) = x(:, 1)
    fam%c(:, 2) = 4*x(:, 6) - 3*x(:, 1) - x(:, 2)
    fam%c(:, 3) = 4*x(:, 5) - 3*x(:, 1) - x(:, 3)
    fam%c(:, 4) = 2*(x(:, 1) + x(:, 2)) - 4*x(:, 6)
    fam%c(:, 5) = 4*(x(:, 1) + x(:, 4) - x(:, 5) - x(:, 6))
    fam%c(:, 6) = 2*(x(:, 1) + x(:, 3)) - 4*x(:, 5)
    if (rwg) then
      do a = 1, 3
        l = norm2(x(:, mod(a, 3) + 1) - x(:, mod(a + 1, 3) + 1))
        do j = 1, 3
          fam%fh(:, j, a) = l*(uv(:, j) - uv(:, a))
        end do
        fam%dh(1:3, a) = 2*l
      end do
    else
      status = pm_err_nonfinite_input
      if (.not.(all(ieee_is_finite(fh(:, 1:m, 1:nbf))) .and. &
           all(ieee_is_finite(dh(1:m, 1:nbf))))) return
      fam%fh(:, 1:m, 1:nbf) = fh(:, 1:m, 1:nbf)
      fam%dh(1:m, 1:nbf) = dh(1:m, 1:nbf)
      status = pm_status_ok
    end if

! Finished
    return
  end subroutine pm_cfamily_set


!=========================================================================================
! Family n x f of the functions of fam (eq:cv-rot).

  pure subroutine pm_cfamily_rotate(fam)
    implicit none

! Parameters
    type(pm_cfamily), intent(inout) :: fam

    fam%rot = .true.
    call pm_cnear_monomials(fam%p, fam%nbf, fam%fh, fam%fm)

! Finished
    return
  end subroutine pm_cfamily_rotate


!=========================================================================================
! Point y and tangents j1, j2 at the reference point (u, v) (eq:cv-map).

  pure subroutine pm_cpoint(c, u, v, y, j1, j2)
    implicit none

! Parameters
    real(dp), intent(in) :: c(3, 6)
    real(dp), value :: u, v
    real(dp), intent(out) :: y(3), j1(3), j2(3)

    y = c(:, 1) + u*(c(:, 2) + u*c(:, 4) + v*c(:, 5)) + v*(c(:, 3) + v*c(:, 6))
    j1 = c(:, 2) + 2*u*c(:, 4) + v*c(:, 5)
    j2 = c(:, 3) + u*c(:, 5) + 2*v*c(:, 6)

! Finished
    return
  end subroutine pm_cpoint


!=========================================================================================
! Vertex orders ot, os of a touching pair: shared vertices first, in the same sequence.

  pure subroutine local_orders(ft, fs, ot, os)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: ft, fs
    integer, intent(out) :: ot(3), os(3)

! Local variables
    integer :: i, j, n
    logical :: ut(3), us(3)

    n = 0
    ut = .false.
    us = .false.
    do i = 1, 3
      do j = 1, 3
        if (sum(abs(ft%v(:, i) - fs%v(:, j))).le.0.0_dp) then
          n = n + 1
          ot(n) = i
          os(n) = j
          ut(i) = .true.
          us(j) = .true.
        end if
      end do
    end do
    j = n
    do i = 1, 3
      if (.not.ut(i)) then
        n = n + 1
        ot(n) = i
      end if
      if (.not.us(i)) then
        j = j + 1
        os(j) = i
      end if
    end do

! Finished
    return
  end subroutine local_orders

end module pm_cmap
