! Point potentials: lossy decay far away, the principal value on the surface, a point on
! an edge that two triangles share, and the default order against order 32.  Runs the
! checks named on the command line.

program test_points
! Constants
  use pm_kinds, only: dp
! Interfaces
  use pm_moments, only: pm_opts, pm_mom_point
  use test_common, only: vt, unit, check, rel, tri, run_checks

  implicit none

  call run_checks(one)

contains

!=========================================================================================
! The check called name.

  subroutine one(name)
    implicit none

! Parameters
    character(len=*), intent(in) :: name

! Local variables
    real(dp) :: x(3, 1), y(3, 5), e
    complex(dp) :: s1(10, 1), sp1(10, 1), gs1(3, 10, 1)
    complex(dp) :: s2(10, 5), sp2(10, 5), gs2(3, 10, 5)
    complex(dp) :: s3(10, 5), sp3(10, 5), gs3(3, 10, 5)
    complex(dp), parameter :: k = (2.0_dp, -0.4_dp)
    complex(dp) :: g(3)
    real(dp), parameter :: q(3, 4) = reshape([1.0_dp, 0.0_dp, 0.0_dp, 0.1_dp, 0.8_dp, &
         0.4_dp, -1.0_dp, 0.2_dp, 0.1_dp, -0.2_dp, -1.0_dp, -0.5_dp], [3, 4])
    integer, parameter :: cuts(3, 4) = reshape([1, 2, 3, 1, 3, 4, 1, 2, 4, 2, &
         3, 4], [3, 4])
    integer :: st, st2, p, m, i

    select case (name)
    case ('lossy_far_vanish')
      x(:, 1) = [1.0_dp/3, 1.0_dp/3, 720.0_dp]
      s1 = 1
      call pm_mom_point(tri(unit), 1, (1.0_dp, 1.0_dp), x, pm_opts(), s1, sp1, gs1, st)
      call check(st.eq.0 .and. maxval(abs(s1(1:3, 1))).le.1.0e-300_dp, &
           'lossy potentials far away vanish instead of overflowing')
    case ('centroid_principal_value')
      ! The centroid of a tilted triangle of 1e-6 at a 3 m offset is on it to the rounding
      ! of its own coordinates: the principal value (S' = 0), not a one-sided limit of
      ! random sign.
      x(:, 1) = (vt(1:3) + vt(4:6) + vt(7:9))/3*1.0e-6_dp + 3.0_dp
      sp1 = 1
      call pm_mom_point(tri(1.0e-6_dp*vt + 3.0_dp), 1, (1.0e6_dp, 0.0_dp), x, &
           pm_opts(), s1, sp1, gs1, st)
      call check(st.eq.0 .and. maxval(abs(sp1(1:3, 1))).le.0 .and. &
           all(abs(gs1(:, 1:3, 1)).lt.huge(1.0_dp)), &
           'centroid of a 1e-6 triangle at a 3 m offset: principal value')
    case ('default_vs_order32')
      ! Points 2e-3 to 3 from the triangle, orders 1 to 3, k = 2 - 0.4i: the default order
      ! within 1e-6 of order 32 for S, S' and grad S.
      y = reshape([0.3_dp, 0.2_dp, 0.002_dp, 0.3_dp, 0.2_dp, 0.1_dp, 0.5_dp, -0.4_dp, &
           0.05_dp, 1.5_dp, 0.3_dp, 0.2_dp, 2.3559_dp, -2.4087_dp, 0.6742_dp], [3, 5])
      e = 0
      st = 0
      do p = 1, 3
        call pm_mom_point(tri(vt), p, k, y, pm_opts(), s2, sp2, gs2, st2)
        st = st + st2
        call pm_mom_point(tri(vt), p, k, y, pm_opts(32), s3, sp3, gs3, st2)
        st = st + st2
        m = (p + 1)*(p + 2)/2
        e = max(e, rel([s2(1:m, :)], [s3(1:m, :)]), rel([sp2(1:m, :)], [sp3(1:m, :)]), &
             rel([gs2(:, 1:m, :)], [gs3(:, 1:m, :)]))
      end do
      call check(st.eq.0 .and. e.gt.0 .and. e.le.1.0e-6_dp, &
           'default order against order 32: S, S'' and grad S within 1e-6')
    case ('inner_edge')
      ! Unit density on the plane quadrilateral q(1:4), x on its diagonal q1 q3: grad S
      ! does not depend on the diagonal that cuts q into two triangles.
      x(:, 1) = 0.6_dp*q(:, 1) + 0.4_dp*q(:, 3)
      g = 0
      st = 0
      do i = 1, 4
        call pm_mom_point(q(:, cuts(:, i)), 1, k, x, pm_opts(), s1, sp1, gs1, st2)
        st = st + st2
        g = g + merge(1, -1, i.le.2)*sum(gs1(:, 1:3, 1), 2)
      end do
      call check(st.eq.0 .and. maxval(abs(g)).le.1.0e-10_dp, &
           'grad S on an inner edge does not depend on the cut of the quadrilateral')
    case default
      call check(.false., 'unknown check '//name)
    end select

! Finished
    return
  end subroutine one

end program test_points
