! Plane-wave moments P_j(d) = int_T' N_j(y) e^(ik d.y) dS of one triangle T', collapsed
! Gauss-Legendre rule, blocks of directions (handbook sec:pw).

module pm_pw
! Constants
  use pm_kinds, only: dp
! Interfaces
  use pm_shapes, only: pm_shape_nodes, pm_max_shapes
  use pm_quadrature, only: pm_gauss_1d, pm_gauss_max_n
  use pm_geom, only: cross3
  use pm_fmath, only: pm_eik

  implicit none

! Private by default.
  private

! Public entities.
  public :: pm_pw_eval
  public :: pm_pw_order

! Constant definitions
  integer, parameter :: ms = pm_max_shapes
  integer, parameter :: block_size = 64

contains

!=========================================================================================
! pm(j, i) = P_j(dirs(:, i)), unit directions, T' = ps, n x n collapsed rule.

  pure subroutine pm_pw_eval(ps, p, k, dirs, n, pm)
    implicit none

! Parameters
    real(dp), intent(in) :: ps(3, 3), dirs(:, :)
    integer, value :: p, n
    complex(dp), value :: k
    complex(dp), intent(inout) :: pm(:, :)

! Local variables
    real(dp) :: x(pm_gauss_max_n), w(pm_gauss_max_n), e2(3), e3(3), t(3), f(0:3, 3)
    real(dp) :: a2(block_size), a3(block_size), r(block_size*pm_gauss_max_n)
    real(dp) :: er(block_size*pm_gauss_max_n), ei(block_size*pm_gauss_max_n)
    real(dp) :: hr(ms, block_size), hi(ms, block_size)
    real(dp) :: gr(ms, block_size), gi(ms, block_size), u, y, wn, c, s
    integer :: abc(3, ms), m, ndir, i0, nc, iu, iv, i, j, l, status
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

      ! b = ((1 - u)(1 - v), u, (1 - u) v), 1 - x(i) = x(n + 1 - i); weight
      ! s (1 - u) w_u w_v, s = 2 area; t = p b;
      ! f(i, c) = prod_{l=1..i} (t(c) - l + 1)/l (own form of pm_shape_eval: other
      ! rounding, do not merge).
      hr(1:m, 1:nc) = 0
      hi(1:m, 1:nc) = 0
      do iu = 1, n
        u = x(iu)
        gr(1:m, 1:nc) = 0
        gi(1:m, 1:nc) = 0
        ! Phases of all n inner nodes in one pm_eik call; lanes l + 1 .. l + nc per node.
        do iv = 1, n
          y = x(n + 1 - iu)*x(iv)
          l = nc*(iv - 1)
          r(l + 1:l + nc) = u*a2(1:nc) + y*a3(1:nc)
        end do
        call pm_eik(k, r, nc*n, er, ei)
        do iv = 1, n
          y = x(n + 1 - iu)*x(iv)
          l = nc*(iv - 1)
          t = p*[x(n + 1 - iu)*x(n + 1 - iv), u, y]
          f(1, :) = t
          f(2, :) = t*(t - 1)/2
          f(3, :) = f(2, :)*(t - 2)/3
          wn = s*w(iu)*w(iv)*x(n + 1 - iu)
          do j = 1, m
            c = wn*f(abc(1, j), 1)*f(abc(2, j), 2)*f(abc(3, j), 3)
            gr(j, 1:nc) = gr(j, 1:nc) + c*er(l + 1:l + nc)
            gi(j, 1:nc) = gi(j, 1:nc) + c*ei(l + 1:l + nc)
          end do
        end do
        hr(1:m, 1:nc) = hr(1:m, 1:nc) + gr(1:m, 1:nc)
        hi(1:m, 1:nc) = hi(1:m, 1:nc) + gi(1:m, 1:nc)
      end do

      ! Vertex 1 phase: P_j(d) = e^(ik d.ps(:, 1)) (hr + i hi).
      do i = 1, nc
        r(i) = dot_product(dirs(:, i0 + i), ps(:, 1))
      end do
      call pm_eik(k, r, nc, er, ei)
      do i = 1, nc
        z = cmplx(er(i), ei(i), dp)
        pm(1:m, i0 + i) = z*cmplx(hr(1:m, i), hi(1:m, i), dp)
      end do
    end do

! Finished
    return
  end subroutine pm_pw_eval


!=========================================================================================
! Collapsed rule order (eq:npw) for 8 digits (<= pm_gauss_max_n + 1; above max: kdiam >
! 168): ceiling of 4.75 + 0.26 kdiam + 0.7 (64 kdiam)^(1/3), kdiam = |k| diam.

  pure integer function pm_pw_order(kdiam)
    implicit none

! Parameters
    real(dp), value :: kdiam

    pm_pw_order = ceiling(min(real(pm_gauss_max_n + 1, dp), 4.75_dp + 0.26_dp*kdiam + &
         0.7_dp*(64*kdiam)**(1/3.0_dp)))

! Finished
    return
  end function pm_pw_order

end module pm_pw
