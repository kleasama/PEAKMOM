! Lagrange nodal shapes of order p <= 3 on a triangle, N_j = prod_i R(abc(i, j), lambda_i)
! with R(a, t) = prod_(k=0..a-1) (p t - k)/(k + 1).  Node order: vertices, the interior
! nodes of edge l from vertex l + 1 to vertex l + 2, interior nodes.

module pm_shapes
! Constants
  use pm_kinds, only: dp, pm_status_ok, pm_err_invalid_argument

  implicit none

! Declare all entities private by default.
  private

! Declare the public entities.
  public :: pm_max_shapes
  public :: pm_shape_nodes
  public :: pm_shape_eval

! Constant definitions
  integer, parameter :: pm_max_order = 3
  integer, parameter :: pm_max_shapes = 10

contains

!=========================================================================================
! Number m = (p + 1)(p + 2)/2 of the shapes of order p.

  pure subroutine pm_shape_count(p, m, status)
    implicit none

! Parameters
    integer, value :: p
    integer, intent(out) :: m, status

    m = 0
    status = pm_err_invalid_argument
    if (p.lt.1 .or. p.gt.pm_max_order) return
    m = (p + 1)*(p + 2)/2
    status = pm_status_ok

! Finished
    return
  end subroutine pm_shape_count


!=========================================================================================
! Multi-indices abc(:, j) of the nodes of order p, node j at sum_i abc(i, j) v_i/p for the
! vertices v_i.

  pure subroutine pm_shape_nodes(p, abc, status)
    implicit none

! Parameters
    integer, value :: p
    integer, intent(out) :: abc(:, :), status

! Local variables
    integer :: m, j, l, a, b, k, ia, ib

    call pm_shape_count(p, m, status)
    if (status.ne.pm_status_ok) return
    abc(:, 1:m) = 0
    do j = 1, 3
      abc(j, j) = p
    end do
    j = 3
    do l = 1, 3
      a = mod(l, 3) + 1
      b = mod(a, 3) + 1
      do k = 1, p - 1
        j = j + 1
        abc(a, j) = p - k
        abc(b, j) = k
      end do
    end do
    do ia = 1, p - 2
      do ib = 1, p - 1 - ia
        j = j + 1
        abc(:, j) = [ia, ib, p - ia - ib]
      end do
    end do

! Finished
    return
  end subroutine pm_shape_nodes


!=========================================================================================
! Values vals(j) = N_j(bary) of the shapes of order p at barycentric coordinates bary.

  pure subroutine pm_shape_eval(p, bary, vals, status)
    implicit none

! Parameters
    integer, value :: p
    real(dp), intent(in) :: bary(3)
    real(dp), intent(out) :: vals(:)
    integer, intent(out) :: status

! Local variables
    real(dp), parameter :: fact(0:3) = [1.0_dp, 1.0_dp, 2.0_dp, 6.0_dp]
    integer :: abc(3, pm_max_shapes), m, c, i, j
    real(dp) :: r(0:pm_max_order, 3)

    call pm_shape_nodes(p, abc, status)
    if (status.ne.pm_status_ok) return
    m = (p + 1)*(p + 2)/2
    ! r(i, c) = R(i, bary(c)).
    do c = 1, 3
      r(0, c) = 1.0_dp
      do i = 1, p
        r(i, c) = r(i - 1, c)*(p*bary(c) - (i - 1))
      end do
      r(0:p, c) = r(0:p, c)/fact(0:p)
    end do
    do j = 1, m
      vals(j) = r(abc(1, j), 1)*r(abc(2, j), 2)*r(abc(3, j), 3)
    end do

! Finished
    return
  end subroutine pm_shape_eval

end module pm_shapes
