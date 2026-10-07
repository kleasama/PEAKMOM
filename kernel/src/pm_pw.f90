! Plane-wave moments P_j(d) = int_T' N_j(y) e^(ik d.y) dS of the nodal shapes N_j by a
! collapsed Gauss-Legendre rule of a-priori order, over blocks of directions.

module pm_pw
! Constants
  use pm_kinds, only: dp
! Interfaces
  use pm_shapes, only: pm_shape_nodes
  use pm_quadrature, only: pm_gauss_1d, pm_gauss_max_n
  use pm_geom, only: cross3
  use pm_far, only: pm_eik

  implicit none

! Declare all entities private by default.
  private

! Declare the public entities.
  public :: pm_pw_eval
  public :: pm_pw_order

! Constant definitions
  integer, parameter :: block_size = 64

contains

!=========================================================================================
! pm(j, i) = P_j(dirs(:, i)) for unit directions on T' = ps, by the n x n collapsed rule
! (n <= pm_gauss_max_n).

  pure subroutine pm_pw_eval(ps, p, k, dirs, n, pm)
    implicit none

! Parameters
    real(dp), intent(in) :: ps(3, 3), dirs(:, :)
    integer, value :: p, n
    complex(dp), value :: k
    complex(dp), intent(inout) :: pm(:, :)

! Local variables
    real(dp) :: x(pm_gauss_max_n), w(pm_gauss_max_n), e2(3), e3(3), t(3), f(0:3, 3)
    real(dp) :: a2(block_size), a3(block_size), r(block_size), er(block_size)
    real(dp) :: ei(block_size), hr(10, block_size), hi(10, block_size)
    real(dp) :: gr(10, block_size), gi(10, block_size), u, y, wn, c, s
    integer :: abc(3, 10), m, ndir, i0, nc, iu, iv, i, j, status
    complex(dp) :: z

    m = (p + 1)*(p + 2)/2
    call pm_gauss_1d(n, x, w, status)
    call pm_shape_nodes(p, abc, status)
    e2 = ps(:, 2) - ps(:, 1)
    e3 = ps(:, 3) - ps(:, 1)
    s = norm2(cross3(e2, e3))
    f(0, :) = 1
    ndir = size(dirs, 2)
    do i0 = 0, ndir - 1, block_size
      nc = min(block_size, ndir - i0)
      do i = 1, nc
        a2(i) = dot_product(dirs(:, i0 + i), e2)
        a3(i) = dot_product(dirs(:, i0 + i), e3)
      end do

      ! Nodes b = ((1 - u)(1 - v), u, (1 - u) v) with 1 - x(i) taken as x(n + 1 - i) and
      ! weights s (1 - u) w_u w_v, s twice the area; t = p b and
      ! f(i, c) = prod_{l=1..i} (t(c) - l + 1)/l.
      hr(1:m, 1:nc) = 0
      hi(1:m, 1:nc) = 0
      do iu = 1, n
        u = x(iu)
        gr(1:m, 1:nc) = 0
        gi(1:m, 1:nc) = 0
        do iv = 1, n
          y = x(n + 1 - iu)*x(iv)
          r(1:nc) = u*a2(1:nc) + y*a3(1:nc)
          call pm_eik(k, r, nc, er, ei)
          t = p*[x(n + 1 - iu)*x(n + 1 - iv), u, y]
          f(1, :) = t
          f(2, :) = t*(t - 1)/2
          f(3, :) = f(2, :)*(t - 2)/3
          wn = s*w(iu)*w(iv)*x(n + 1 - iu)
          do j = 1, m
            c = wn*f(abc(1, j), 1)*f(abc(2, j), 2)*f(abc(3, j), 3)
            gr(j, 1:nc) = gr(j, 1:nc) + c*er(1:nc)
            gi(j, 1:nc) = gi(j, 1:nc) + c*ei(1:nc)
          end do
        end do
        hr(1:m, 1:nc) = hr(1:m, 1:nc) + gr(1:m, 1:nc)
        hi(1:m, 1:nc) = hi(1:m, 1:nc) + gi(1:m, 1:nc)
      end do

      ! Phase of vertex 1: P_j(d) = e^(ik d.ps(:, 1)) (hr + i hi).
      do i = 1, nc
        r(1) = dot_product(dirs(:, i0 + i), ps(:, 1))
        call pm_eik(k, r, 1, er, ei)
        z = cmplx(er(1), ei(1), dp)
        pm(1:m, i0 + i) = z*cmplx(hr(1:m, i), hi(1:m, i), dp)
      end do
    end do

! Finished
    return
  end subroutine pm_pw_eval


!=========================================================================================
! Collapsed rule order for relative error tol, at most pm_gauss_max_n: the ceiling of
! 4.75 + 0.26 kdiam + 0.7 (kdiam L^2)^(1/3), kdiam = |k| diam, L = max(0, log10(1/tol)).

  pure integer function pm_pw_order(kdiam, tol)
    implicit none

! Parameters
    real(dp), value :: kdiam, tol

! Local variables
    real(dp) :: l

    l = max(0.0_dp, log10(1/tol))
    pm_pw_order = ceiling(min(real(pm_gauss_max_n, dp), 4.75_dp + 0.26_dp*kdiam + &
         0.7_dp*(kdiam*l*l)**(1/3.0_dp)))

! Finished
    return
  end function pm_pw_order

end module pm_pw
