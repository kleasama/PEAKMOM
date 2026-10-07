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
! The multi-indices of the nodes, node_abc(:, j, p), in the node order above.
  integer, parameter :: node_abc(3, pm_max_shapes, pm_max_order) = reshape([ &
       1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, &
       0, 0, 0, &
       2, 0, 0, 0, 2, 0, 0, 0, 2, 0, 1, 1, 1, 0, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, &
       0, 0, 0, &
       3, 0, 0, 0, 3, 0, 0, 0, 3, 0, 2, 1, 0, 1, 2, 1, 0, 2, 2, 0, 1, 2, 1, 0, 1, 2, 0, &
       1, 1, 1], [3, pm_max_shapes, pm_max_order])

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
    integer :: m

    call pm_shape_count(p, m, status)
    if (status.ne.pm_status_ok) return
    abc(:, 1:m) = node_abc(:, 1:m, p)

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
    real(dp), parameter :: rfact(0:3) = [1.0_dp, 1.0_dp, 0.5_dp, 1.0_dp/6]
    integer :: m, c, k, j
    real(dp) :: r(0:pm_max_order, 3)

    call pm_shape_count(p, m, status)
    if (status.ne.pm_status_ok) return
    ! r(k, c) = R(k, bary(c)).
    do c = 1, 3
      r(0, c) = 1.0_dp
      do k = 1, p
        r(k, c) = r(k - 1, c)*(p*bary(c) - (k - 1))
      end do
      r(0:p, c) = r(0:p, c)*rfact(0:p)
    end do
    do j = 1, m
      vals(j) = r(node_abc(1, j, p), 1)*r(node_abc(2, j, p), 2)*r(node_abc(3, j, p), 3)
    end do

! Finished
    return
  end subroutine pm_shape_eval

end module pm_shapes
